import aiohttp
import asyncio
import nest_asyncio
import os
import json
import requests

from concurrent.futures import ThreadPoolExecutor, as_completed

from chembl_webresource_client.new_client import new_client

from multiprocessing import Pool, cpu_count, get_context
from multiprocessing.pool import ThreadPool
import pandas as pd
from tqdm import tqdm

from pipeline.task_registry import register_task

from pipeline.logger import setup_logger

logger = setup_logger(
    __name__,
    debug_mode=False,
    simple_format=True
)

@register_task(
    "retrieve_chembl_assays",
    category="ADME",
    description="Retrieve assay metadata from CHEMBL API"
)
def retrieve_chembl_assays(config, data=None):

    BASE_URL = "https://www.ebi.ac.uk/chembl/api/data/assay.json"
    LIMIT = config.get("limit", 1000)

    params = {
        "assay_type__in": "A,P",
        "limit": LIMIT
    }

    r = requests.get(BASE_URL, params=params)
    meta = r.json()

    total = meta["page_meta"]["total_count"]
    pages = (total + LIMIT - 1) // LIMIT

    def fetch_page(page):

        p = {
            "assay_type__in": "A,P",
            "limit": LIMIT,
            "offset": page * LIMIT
        }

        r = requests.get(BASE_URL, params=p)
        return r.json()["assays"]

    results = []

    with ThreadPoolExecutor(max_workers=4) as executor:

        futures = [executor.submit(fetch_page, p) for p in range(pages)]

        for f in tqdm(as_completed(futures), total=pages, desc="Downloading assays"):
            results.extend(f.result())

    assay_df = pd.DataFrame(results)

    logger.info(f"Retrieved {len(assay_df)} ADME assays")

    return {"assays": assay_df}

@register_task(
    "filter_assays_by_keywords",
    category="ADME",
    description="Filter CHEMBL assays using keyword matching"
)
def filter_assays_by_keywords(config, assays=None):

    if isinstance(assays, dict):
        assays = assays["assays"]

    assay_keywords = config.get("assay_keywords", {})

    assays["description"] = assays["description"].fillna("").str.lower()

    filtered = []

    for category, keywords in assay_keywords.items():

        mask = assays["description"].apply(
            lambda x: any(k in x for k in keywords)
        )

        tmp = assays[mask].copy()
        tmp["category"] = category

        filtered.append(tmp)

    filtered_df = pd.concat(filtered)

    assay_ids = {
        cat: filtered_df.loc[
            filtered_df["category"] == cat,
            "assay_chembl_id"
        ].unique().tolist()
        for cat in assay_keywords.keys()
    }

    return {
        "assay_ids": assay_ids,
        "filtered_assays": filtered_df
    }

@register_task(
    "retrieve_assay_activities",
    category="ADME",
    description="Retrieve activity records for selected assays"
)
def retrieve_assay_activities(config, assay_ids=None):
    """
    Retrieve ChEMBL activities with:

      - bounded concurrency
      - explicit request timeouts
      - retries with exponential backoff
      - pagination validation
      - per-batch disk checkpoints
      - resumable downloads
      - explicit failure on incomplete retrieval

    A checkpoint is written only after an entire batch,
    including all its pages, has completed successfully.
    """

    import hashlib
    import random
    from urllib.parse import urljoin

    if isinstance(assay_ids, dict) and "assay_ids" in assay_ids:
        assay_ids = assay_ids["assay_ids"]

    if not isinstance(assay_ids, dict):
        raise ValueError(
            "retrieve_assay_activities expected a dictionary "
            "of assay categories and assay IDs"
        )

    # ---------------------------------------------------------
    # Configuration
    # ---------------------------------------------------------

    BATCH_SIZE = int(config.get("batch_size", 50))

    MAX_CONCURRENT_REQUESTS = int(
        config.get("max_concurrent_requests", 4)
    )

    MAX_RETRIES = int(
        config.get("chembl_max_retries", 6)
    )

    REQUEST_TIMEOUT = float(
        config.get("chembl_request_timeout", 120)
    )

    CONNECT_TIMEOUT = float(
        config.get("chembl_connect_timeout", 30)
    )

    READ_TIMEOUT = float(
        config.get("chembl_read_timeout", 90)
    )

    BASE_DELAY = float(
        config.get("chembl_retry_base_delay", 2)
    )

    targets = config.get("targets", {})

    BASE_URL = (
        "https://www.ebi.ac.uk/chembl/api/data/activity.json"
    )

    OUTPUT_DIR = config.get(
        "output", {}
    ).get(
        "directory",
        "outputs/adme"
    )

    CACHE_DIR = os.path.join(
        OUTPUT_DIR,
        "_activity_checkpoints"
    )

    os.makedirs(CACHE_DIR, exist_ok=True)

    if BATCH_SIZE <= 0:
        raise ValueError("batch_size must be positive")

    if MAX_CONCURRENT_REQUESTS <= 0:
        raise ValueError(
            "max_concurrent_requests must be positive"
        )

    if MAX_RETRIES < 0:
        raise ValueError(
            "chembl_max_retries cannot be negative"
        )

    # ---------------------------------------------------------
    # Fields to retrieve
    # ---------------------------------------------------------

    fields = [
        "activity_id",
        "assay_chembl_id",
        "molecule_chembl_id",
        "standard_type",
        "standard_units",
        "standard_value",
        "relation",
        "target_chembl_id",

        # Original reported activity fields
        "published_type",
        "published_value",
        "published_units",
        "published_relation",
    ]

    fields_string = ",".join(fields)

    # ---------------------------------------------------------
    # Build a reproducible checkpoint identifier.
    #
    # The checkpoint depends on:
    #   - retrieval type
    #   - exact assay IDs
    #   - requested fields
    #
    # This prevents reuse when the batch contents change.
    # ---------------------------------------------------------

    def checkpoint_path(category, batch, retrieval_type):

        payload = {
            "retrieval_type": retrieval_type,
            "ids": sorted(batch),
            "fields": fields,
            "api": BASE_URL,
        }

        encoded = json.dumps(
            payload,
            sort_keys=True,
        ).encode("utf-8")

        digest = hashlib.sha256(
            encoded
        ).hexdigest()[:20]

        safe_category = "".join(
            c if c.isalnum() or c in "-_" else "_"
            for c in category
        )

        return os.path.join(
            CACHE_DIR,
            f"{safe_category}_{retrieval_type}_{digest}.json"
        )

    # ---------------------------------------------------------
    # Robust HTTP JSON retrieval
    # ---------------------------------------------------------

    async def fetch_json(session, url, params=None):

        for attempt in range(MAX_RETRIES + 1):

            try:

                async with session.get(
                    url,
                    params=params,
                ) as response:

                    if response.status in {
                        429,
                        500,
                        502,
                        503,
                        504,
                    }:

                        retry_after = response.headers.get(
                            "Retry-After"
                        )

                        if attempt == MAX_RETRIES:
                            response.raise_for_status()

                        delay = min(
                            BASE_DELAY * (2 ** attempt),
                            60.0,
                        )

                        if retry_after is not None:
                            try:
                                delay = max(
                                    delay,
                                    float(retry_after),
                                )
                            except ValueError:
                                pass

                        delay += random.uniform(0, 1)

                        logger.warning(
                            f"ChEMBL HTTP {response.status}; "
                            f"retry {attempt + 1}/{MAX_RETRIES} "
                            f"after {delay:.1f}s"
                        )

                    else:

                        response.raise_for_status()

                        data = await response.json()

                        if not isinstance(data, dict):
                            raise ValueError(
                                "ChEMBL returned a non-dictionary "
                                f"JSON response: {url}"
                            )

                        return data

            except (
                asyncio.TimeoutError,
                aiohttp.ClientConnectionError,
                aiohttp.ServerDisconnectedError,
                aiohttp.ClientPayloadError,
            ) as exc:

                if attempt == MAX_RETRIES:
                    raise RuntimeError(
                        "ChEMBL request failed after "
                        f"{MAX_RETRIES + 1} attempts: {url}"
                    ) from exc

                delay = min(
                    BASE_DELAY * (2 ** attempt),
                    60.0,
                )

                delay += random.uniform(0, 1)

                logger.warning(
                    f"ChEMBL request error "
                    f"({type(exc).__name__}); "
                    f"retry {attempt + 1}/{MAX_RETRIES} "
                    f"after {delay:.1f}s"
                )

            # Sleep outside the HTTP response context.
            await asyncio.sleep(delay)

        raise RuntimeError(
            f"ChEMBL retries exhausted for {url}"
        )

    # ---------------------------------------------------------
    # Retrieve all pages for one assay batch.
    # ---------------------------------------------------------

    async def fetch_batch(session, batch):

        params = {
            "assay_chembl_id__in": ",".join(batch),
            "only": fields_string,
            "limit": 1000,
            "order_by": "activity_id",
        }

        url = BASE_URL
        results = []

        expected_total = None
        visited_urls = set()

        while url:

            # Detect accidental pagination loops.
            page_key = (
                url,
                tuple(sorted(params.items()))
                if params is not None
                else None,
            )

            if page_key in visited_urls:
                raise RuntimeError(
                    f"ChEMBL pagination loop detected: {url}"
                )

            visited_urls.add(page_key)

            data = await fetch_json(
                session,
                url,
                params=params,
            )

            if (
                "activities" not in data
                or "page_meta" not in data
            ):
                raise RuntimeError(
                    "Incomplete ChEMBL API response. "
                    f"Keys: {list(data.keys())}"
                )

            activities = data["activities"]
            page_meta = data["page_meta"]

            if (
                not isinstance(activities, list)
                or not isinstance(page_meta, dict)
            ):
                raise RuntimeError(
                    f"Malformed ChEMBL pagination response: {url}"
                )

            if expected_total is None:
                expected_total = page_meta.get(
                    "total_count"
                )

                if expected_total is None:
                    raise RuntimeError(
                        "ChEMBL response missing total_count"
                    )

                expected_total = int(expected_total)

            results.extend(activities)

            next_url = page_meta.get("next")

            if next_url:

                url = urljoin(
                    "https://www.ebi.ac.uk",
                    next_url,
                )

                # The next URL already contains its query.
                params = None

            else:
                url = None

        # -----------------------------------------------------
        # Verify that every activity was retrieved.
        # -----------------------------------------------------

        if len(results) != expected_total:
            raise RuntimeError(
                "Incomplete ChEMBL batch retrieval: "
                f"expected {expected_total:,} activities, "
                f"received {len(results):,}"
            )

        return results

    # ---------------------------------------------------------
    # Retrieve target-based activities.
    # ---------------------------------------------------------

    async def fetch_target_activities(
        session,
        target_name,
        target_id,
    ):

        params = {
            "target_chembl_id": target_id,
            "assay_type": "B",
            "limit": 1000,
            "order_by": "activity_id",
        }

        url = BASE_URL
        results = []
        expected_total = None
        visited_urls = set()

        while url:

            page_key = (
                url,
                tuple(sorted(params.items()))
                if params is not None
                else None,
            )

            if page_key in visited_urls:
                raise RuntimeError(
                    f"Pagination loop for {target_name}"
                )

            visited_urls.add(page_key)

            data = await fetch_json(
                session,
                url,
                params=params,
            )

            if (
                "activities" not in data
                or "page_meta" not in data
            ):
                raise RuntimeError(
                    f"Invalid ChEMBL response for {target_name}"
                )

            if expected_total is None:
                total = data["page_meta"].get(
                    "total_count"
                )

                if total is None:
                    raise RuntimeError(
                        f"Missing total_count for {target_name}"
                    )

                expected_total = int(total)

            results.extend(data["activities"])

            next_url = data["page_meta"].get("next")

            if next_url:
                url = urljoin(
                    "https://www.ebi.ac.uk",
                    next_url,
                )
                params = None
            else:
                url = None

        if len(results) != expected_total:
            raise RuntimeError(
                f"{target_name}: expected "
                f"{expected_total:,} activities, "
                f"received {len(results):,}"
            )

        return results

    # ---------------------------------------------------------
    # Checkpoint helpers
    # ---------------------------------------------------------

    def load_checkpoint(path):

        if not os.path.exists(path):
            return None

        try:
            with open(path, "r") as f:
                data = json.load(f)

            if not isinstance(data, list):
                raise ValueError(
                    "Checkpoint does not contain a list"
                )

            return data

        except (
            OSError,
            ValueError,
            json.JSONDecodeError,
        ) as exc:

            logger.warning(
                f"Invalid checkpoint {path}: {exc}. "
                "Batch will be downloaded again."
            )

            return None

    def save_checkpoint(path, records):

        temporary_path = path + ".tmp"

        with open(temporary_path, "w") as f:
            json.dump(records, f)

        # Atomic replacement prevents partial checkpoint files.
        os.replace(
            temporary_path,
            path,
        )

    # ---------------------------------------------------------
    # Retrieve or reuse one completed batch.
    # ---------------------------------------------------------

    async def retrieve_batch_with_checkpoint(
        session,
        semaphore,
        category,
        batch,
        retrieval_type="assay",
    ):

        path = checkpoint_path(
            category,
            batch,
            retrieval_type,
        )

        cached = load_checkpoint(path)

        if cached is not None:
            return cached

        async with semaphore:

            if retrieval_type == "assay":

                records = await fetch_batch(
                    session,
                    batch,
                )

            elif retrieval_type == "target":

                target_id = batch[0]

                records = await fetch_target_activities(
                    session,
                    category,
                    target_id,
                )

            else:
                raise ValueError(
                    f"Unknown retrieval type: {retrieval_type}"
                )

            save_checkpoint(
                path,
                records,
            )

            return records

    # ---------------------------------------------------------
    # Main asynchronous retrieval.
    # ---------------------------------------------------------

    async def run_retrieval():

        all_results = {}

        timeout = aiohttp.ClientTimeout(
            total=REQUEST_TIMEOUT,
            connect=CONNECT_TIMEOUT,
            sock_connect=CONNECT_TIMEOUT,
            sock_read=READ_TIMEOUT,
        )

        connector = aiohttp.TCPConnector(
            limit=MAX_CONCURRENT_REQUESTS,
            limit_per_host=MAX_CONCURRENT_REQUESTS,
        )

        semaphore = asyncio.Semaphore(
            MAX_CONCURRENT_REQUESTS
        )

        async with aiohttp.ClientSession(
            connector=connector,
            timeout=timeout,
        ) as session:

            # -------------------------------------------------
            # ADME assay categories
            # -------------------------------------------------

            for category, ids in assay_ids.items():

                logger.info(
                    f"Fetching {category} activities"
                )

                # Remove duplicate assay IDs.
                ids = list(dict.fromkeys(ids))

                batches = [
                    ids[i:i + BATCH_SIZE]
                    for i in range(
                        0,
                        len(ids),
                        BATCH_SIZE,
                    )
                ]

                tasks = [
                    asyncio.create_task(
                        retrieve_batch_with_checkpoint(
                            session=session,
                            semaphore=semaphore,
                            category=category,
                            batch=batch,
                            retrieval_type="assay",
                        )
                    )
                    for batch in batches
                ]

                results = []

                try:

                    for future in tqdm(
                        asyncio.as_completed(tasks),
                        total=len(tasks),
                        desc=f"Fetching {category}",
                    ):

                        batch_results = await future

                        results.extend(
                            batch_results
                        )

                except Exception:

                    # Stop unfinished downloads.
                    for task in tasks:
                        if not task.done():
                            task.cancel()

                    await asyncio.gather(
                        *tasks,
                        return_exceptions=True,
                    )

                    raise

                logger.info(
                    f"Retrieved {len(results):,} "
                    f"{category} activity records"
                )

                all_results[category] = results

            # -------------------------------------------------
            # Target-based retrieval
            # -------------------------------------------------

            for target_name, target_id in targets.items():

                logger.info(
                    f"Fetching {target_name} activities "
                    f"via target {target_id}"
                )

                records = (
                    await retrieve_batch_with_checkpoint(
                        session=session,
                        semaphore=semaphore,
                        category=target_name,
                        batch=[target_id],
                        retrieval_type="target",
                    )
                )

                logger.info(
                    f"Retrieved {len(records):,} "
                    f"{target_name} activity records"
                )

                all_results[target_name] = records

        return all_results

    results = asyncio.run(
        run_retrieval()
    )

    return {
        "activities": results
    }

nest_asyncio.apply()  # nested asyncio loops work in notebooks or pipelines

@register_task(
    "enrich_activity_metadata",
    category="ADME",
    description="Fetch molecule, assay and target metadata in parallel using aiohttp"
)
def enrich_activity_metadata(config, activities=None):
    """
    Enrich per-assay activity records with molecule SMILES, assay description/type, and target organism.

    Uses in-memory caching so each molecule/assay/target is only fetched once.
    """

    BASE_URL = "https://www.ebi.ac.uk/chembl/api/data"
    MAX_CONCURRENT = config.get("max_concurrent", 30)
    BATCH_SIZE = config.get("batch_size", 100)
    OUTPUT_DIR = config.get("output", {}).get("directory", "outputs/adme")
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    RELEVANT_FIELDS = [
        "activity_id",
        "assay_chembl_id",
        "molecule_chembl_id",
        "standard_type",
        "standard_units",
        "relation",
        "standard_value",
        "target_chembl_id",
        "published_type",
        "published_value",
        "published_units",
        "published_relation",        
    ]

    if activities is None:
        raise ValueError("No activities provided to enrich_activity_metadata()")

    if isinstance(activities, dict) and "activities" in activities:
        activities = activities["activities"]

    # CACHES 
    mol_cache = {}
    assay_cache = {}
    target_cache = {}

    # Robust async fetch 
    async def fetch_json(session, url, max_retries=3, base_delay=1.0):
        for attempt in range(max_retries + 1):
            try:
                async with session.get(url) as response:
                    if response.status == 200:
                        return await response.json()
                    elif response.status in {429, 500, 502, 503, 504}:
                        await asyncio.sleep(base_delay * (2 ** attempt))
                    else:
                        return None
            except Exception:
                await asyncio.sleep(base_delay * (2 ** attempt))
        return None

    async def enrich_activity_api(session, act):

        record = {field: act.get(field) for field in RELEVANT_FIELDS}

        record.update({
            "smiles": None,
            "assay_description": None,
            "assay_type": None,
            "target_organism": None,
            "error": None
        })

        try:

            mol_id = record.get("molecule_chembl_id")
            assay_id = record.get("assay_chembl_id")
            target_id = record.get("target_chembl_id")

            # MOLECULE 
            if mol_id:
                if mol_id not in mol_cache:
                    mol_url = f"{BASE_URL}/molecule/{mol_id}.json"
                    mol_json = await fetch_json(session, mol_url)
                    mol_cache[mol_id] = (
                        (mol_json or {})
                        .get("molecule_structures", {})
                        .get("canonical_smiles")
                    )
                record["smiles"] = mol_cache[mol_id]

            # ASSAY 
            if assay_id:
                if assay_id not in assay_cache:
                    assay_url = f"{BASE_URL}/assay/{assay_id}.json"
                    assay_json = await fetch_json(session, assay_url)

                    assay_cache[assay_id] = {
                        "description": (assay_json or {}).get("description"),
                        "assay_type": (assay_json or {}).get("assay_type"),
                    }

                record["assay_description"] = assay_cache[assay_id]["description"]
                record["assay_type"] = assay_cache[assay_id]["assay_type"]

            # TARGET 
            if target_id:
                if target_id not in target_cache:
                    target_url = f"{BASE_URL}/target/{target_id}.json"
                    target_json = await fetch_json(session, target_url)

                    target_cache[target_id] = (target_json or {}).get("organism")

                record["target_organism"] = target_cache[target_id]

        except Exception as e:
            record["error"] = str(e)

        return record

    def load_existing_records(assay_name):

        enriched_cat = []
        outfile = os.path.join(OUTPUT_DIR, f"{assay_name}.jsonl")

        if os.path.exists(outfile):
            with open(outfile, "r") as f:
                for line in f:
                    try:
                        enriched_cat.append(json.loads(line))
                    except Exception:
                        continue

        return enriched_cat

    async def enrich_category(assay_name, acts):

        acts = [a for a in acts if isinstance(a, dict)]

        current_activity_ids = {
            a.get("activity_id")
            for a in acts
            if a.get("activity_id") is not None
        }

        enriched_cat = [
            r
            for r in load_existing_records(assay_name)
            if r.get("activity_id") in current_activity_ids
        ]

        processed_ids = {
            r.get("activity_id")
            for r in enriched_cat
        }

        remaining_acts = [
            a for a in acts if a.get("activity_id") not in processed_ids
        ]

        total_acts = len(remaining_acts)

        pbar = tqdm(total=total_acts, desc=assay_name, unit="activity")

        outfile = os.path.join(OUTPUT_DIR, f"{assay_name}.jsonl")
        connector = aiohttp.TCPConnector(limit_per_host=MAX_CONCURRENT)

        async with aiohttp.ClientSession(connector=connector) as session:
            with open(outfile, "a") as f_out:
                for i in range(0, total_acts, BATCH_SIZE):

                    batch = remaining_acts[i:i + BATCH_SIZE]

                    tasks = [
                        enrich_activity_api(session, act)
                        for act in batch
                    ]

                    for fut in asyncio.as_completed(tasks):
                        enriched = await fut
                        enriched_cat.append(enriched)
                        f_out.write(json.dumps(enriched) + "\n")
                        f_out.flush()
                        pbar.update(1)

        pbar.close()

        return enriched_cat

    async def run_all():
        results = {}

        for assay_name, acts in activities.items():
            logger.info(f"Enriching {assay_name}")
            results[assay_name] = await enrich_category(assay_name, acts)
        return results

    logger.info("Supplementing ADME activities with assay metadata")

    enriched_data = asyncio.run(run_all())

    return enriched_data
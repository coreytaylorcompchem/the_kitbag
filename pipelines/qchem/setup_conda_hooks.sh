#!/usr/bin/env bash

set -euo pipefail

# ---------------------------------------------------------------------------
# Install runtime activation hooks required by the qchem pipeline.
#
# Usage:
#
#   conda activate qchem_py311
#   ./scripts/setup_conda_hooks.sh
#
# This modifies only the currently active Conda environment.
# It does not require sudo or modify system-wide configuration.
# ---------------------------------------------------------------------------

if [[ -z "${CONDA_PREFIX:-}" ]]; then
    echo "ERROR: No Conda environment is currently active." >&2
    echo "Activate the qchem environment first:" >&2
    echo "  conda activate qchem_py311" >&2
    exit 1
fi

echo "Installing qchem environment hooks into:"
echo "  ${CONDA_PREFIX}"

ACTIVATE_DIR="${CONDA_PREFIX}/etc/conda/activate.d"
DEACTIVATE_DIR="${CONDA_PREFIX}/etc/conda/deactivate.d"

mkdir -p "${ACTIVATE_DIR}"
mkdir -p "${DEACTIVATE_DIR}"

# ---------------------------------------------------------------------------
# Activation hook
# ---------------------------------------------------------------------------

cat > "${ACTIVATE_DIR}/qchem_runtime.sh" <<'EOF'
#!/usr/bin/env bash

# Preserve the user's previous LD_LIBRARY_PATH.
export _QCHEM_OLD_LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}"

# Conda's OpenMPI libraries live here. ORCA 6.1.x requires these
# libraries to be visible to its MPI worker processes.
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
EOF

# ---------------------------------------------------------------------------
# Deactivation hook
# ---------------------------------------------------------------------------

cat > "${DEACTIVATE_DIR}/qchem_runtime.sh" <<'EOF'
#!/usr/bin/env bash

# Restore the state from before this environment was activated.
if [[ -n "${_QCHEM_OLD_LD_LIBRARY_PATH+x}" ]]; then
    export LD_LIBRARY_PATH="${_QCHEM_OLD_LD_LIBRARY_PATH}"
    unset _QCHEM_OLD_LD_LIBRARY_PATH
else
    unset LD_LIBRARY_PATH
fi
EOF

chmod +x \
    "${ACTIVATE_DIR}/qchem_runtime.sh" \
    "${DEACTIVATE_DIR}/qchem_runtime.sh"

echo
echo "Hooks installed successfully."
echo
echo "To load them now, reactivate the environment:"
echo
echo "  conda deactivate"
echo "  conda activate $(basename "${CONDA_PREFIX}")"
echo
echo "Then verify with:"
echo
echo '  echo "$LD_LIBRARY_PATH"'
echo '  python -c '\''import os; print(os.environ.get("LD_LIBRARY_PATH"))'\'''

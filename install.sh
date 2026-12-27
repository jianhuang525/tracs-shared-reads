#!/usr/bin/env bash
# Reuse the existing conda environment; all builds use bundled source archives.
cd -- "$(dirname -- "${BASH_SOURCE[0]}")" || exit 1

if [ "${CONDA_DEFAULT_ENV:-}" != tracs ]; then
    if ! command -v conda >/dev/null 2>&1; then
        printf '%s\n' 'Activate the existing conda tracs environment, then run bash install.sh.' >&2
        exit 1
    fi
    conda_base=$(conda info --base) || exit 1
    source "$conda_base/etc/profile.d/conda.sh" || exit 1
    conda activate tracs || exit 1
fi

for tool in python minimap2 samtools htsbox sourmash gzip make; do
    command -v "$tool" >/dev/null 2>&1 || { printf 'Missing tool in tracs environment: %s\n' "$tool" >&2; exit 1; }
done

version=$(minimap2 --version) || exit 1
case "$version" in
    2.30-r1287|2.31-r1302) ;;
    *) printf 'Unsupported minimap2 version: %s (expected exactly 2.30-r1287 or 2.31-r1302 from the bundled sources)\n' "$version" >&2; exit 1 ;;
esac
release=${version%%-r*}

python - <<'PY'
import hashlib
import importlib
import inspect
import os
from pathlib import Path
import shlex
import shutil
import sys

if sys.version_info < (3, 11):
    raise SystemExit('Python >= 3.11 is required in conda tracs.')
compiler = shlex.split(os.environ.get('CC', 'cc'))
if not compiler or shutil.which(compiler[0]) is None:
    raise SystemExit('Missing compiler: set CC to a working compiler command (default: cc).')
try:
    align = importlib.import_module('tracs.align')
    extension = importlib.import_module('TRACS')
except ImportError as error:
    raise SystemExit(f'{error}\nInstall bundled vendor/tracs-v1.1.4.tar.gz offline in tracs; see README.')
source = Path(inspect.getsourcefile(align))
expected = '46d7b433e356dccebfb2af808633640f5b99af4b0cacfc2ac22365d7b6cb6452'
if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
    raise SystemExit('Unsupported tracs.align SHA256. Install vendor/tracs-v1.1.4.tar.gz offline in tracs; see README. The environment was not modified.')
if not callable(getattr(extension, 'calculate_posteriors', None)):
    raise SystemExit('TRACS extension lacks calculate_posteriors; install the bundled TRACS source offline.')
print('TRACS source and extension verified.')
PY
if [ "$?" -ne 0 ]; then exit 1; fi

for archive in "vendor/minimap2-v$release.tar.gz" vendor/htsbox-counts-source.tar.gz vendor/zlib-1.4.tar.gz; do
    [ -f "$archive" ] || { printf 'Missing offline source: %s\n' "$archive" >&2; exit 1; }
    gzip -t "$archive" || exit 1
done
if [ -e build/mapper ] || [ -L build/mapper ]; then
    printf '%s\n' 'build/mapper already exists. Preserve the existing build; use a fresh package directory for installation.' >&2
    exit 1
fi
mkdir -p build || exit 1
python tracs_shared.py build --output build/mapper --threads 8 --source-tar "vendor/minimap2-v$release.tar.gz" || exit 1
python build_counts.py --output build/counts --threads 8 || exit 1
printf '%s\n' 'Offline build complete. Run samples with python run_samples.py.'

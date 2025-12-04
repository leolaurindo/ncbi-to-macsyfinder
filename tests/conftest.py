import sys
from pathlib import Path

# Ensure the project root (containing the 'cli' package) is importable when tests
# are run without an editable install.
ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

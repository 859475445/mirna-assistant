"""One request to the local workflow controller. The host supplies the LLM."""
from pathlib import Path
import os, sys
root = Path(__file__).resolve().parent
if Path.cwd().is_relative_to(root) and not any(x in sys.argv for x in ("--help","-h")):
    sys.exit("Use a separate workspace outside the source repository.")
os.execv(sys.executable, [sys.executable, "-B", str(root/"skills/mirna-intelligence/scripts/chain.py"), *sys.argv[1:]])

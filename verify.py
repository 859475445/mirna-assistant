from pathlib import Path
import hashlib,sys,subprocess
root=Path(__file__).resolve().parent
for line in (root/"SHA256SUMS").read_text().splitlines():
    digest,name=line.split("  ",1)
    if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
        sys.exit("Checksum mismatch: "+name)
print("Integrity OK",flush=True)
for d in sorted((root/"skills").glob("mirna-*/scripts")):
    print(d.parent.name,flush=True)
    subprocess.run([sys.executable,"-B","-m","unittest","discover","-s",str(d),"-v"],check=True)

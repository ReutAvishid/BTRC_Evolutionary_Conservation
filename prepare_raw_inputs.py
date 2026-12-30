"""Reassemble the large original structure ZIP and verify archived input SHA-256s."""
import hashlib,json,shutil
from pathlib import Path
root=Path(__file__).resolve().parent
manifest=json.loads((root/'raw_input_manifest.json').read_text())
for entry in manifest:
    dst=root/entry['path']
    if entry['parts'] and not dst.exists():
        dst.parent.mkdir(parents=True,exist_ok=True)
        with dst.open('wb') as out:
            for rel in entry['parts']:
                with (root/rel).open('rb') as part: shutil.copyfileobj(part,out)
    if dst.stat().st_size!=entry['bytes'] or hashlib.sha256(dst.read_bytes()).hexdigest()!=entry['sha256']:
        raise RuntimeError(f"Checksum or size mismatch: {entry['path']}")
print(f"PASS: {len(manifest)} original source files verified.")

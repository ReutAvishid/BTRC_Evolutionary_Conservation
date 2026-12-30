"""Verify archived inputs and reproduce the 17 final CSV outputs without overwriting them."""
import hashlib, json, shutil, subprocess, sys, tempfile
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
expected=json.loads((root/'final_research/QC.json').read_text())
validation=json.loads((root/'replay_validation.json').read_text())
for rel,digest in expected['source_sha256'].items():
    path=root/rel
    if hashlib.sha256(path.read_bytes()).hexdigest()!=digest: raise RuntimeError(f'Input changed: {rel}')
with tempfile.TemporaryDirectory(prefix='btrc-replay-') as temp:
    target=Path(temp)
    for rel in expected['source_sha256']:
        dst=target/rel; dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(root/rel,dst)
    script='final_research/final_BTRC_research_analysis.py'
    (target/script).parent.mkdir(parents=True,exist_ok=True); shutil.copy2(root/script,target/script)
    subprocess.run([sys.executable,str(target/script)],cwd=target,check=True)
    for item in validation['tables']:
        filename=item['file']; rel=Path('final_research')/filename
        pd.testing.assert_frame_equal(pd.read_csv(root/rel,low_memory=False),pd.read_csv(target/rel,low_memory=False),check_dtype=False,check_exact=False,rtol=1e-10,atol=1e-12)
        print('MATCH',filename)
    assert json.loads((target/'final_research/QC.json').read_text())==expected
print(f"PASS: {len(validation['tables'])} final CSV tables and QC metadata match.")

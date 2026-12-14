"""Restore losslessly compressed historical inputs, checking the original digest."""
from pathlib import Path
import gzip,hashlib,json
ROOT=Path(__file__).resolve().parents[1]
for item in json.loads((ROOT/'metadata/payloads.json').read_text()):
    data=gzip.decompress((ROOT/item['stored']).read_bytes())
    if len(data)!=item['bytes'] or hashlib.sha256(data).hexdigest()!=item['sha256']:
        raise RuntimeError('Payload integrity failure: '+item['stored'])
    target=ROOT/item['restored']
    if target.exists() and target.read_bytes()!=data:
        raise RuntimeError('Refusing to replace different existing data: '+str(target))
    target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(data)
    print('Restored',item['restored'],len(data),'bytes')

#!/usr/bin/env python3
"""Check every distributed file against the manifest."""
from pathlib import Path
import hashlib, json
ROOT=Path(__file__).resolve().parents[1]

def main():
    manifest=json.loads((ROOT/'MANIFEST.json').read_text())
    for name,record in manifest['files'].items():
        path=ROOT/name
        if path.resolve().is_relative_to(ROOT) is False:raise ValueError('Invalid manifest path')
        data=path.read_bytes()
        if len(data)!=record['bytes'] or hashlib.sha256(data).hexdigest()!=record['sha256']:
            raise ValueError('Manifest mismatch: '+name)
    print(json.dumps(dict(status='PASS',files=len(manifest['files'])),indent=2))
if __name__=='__main__':main()

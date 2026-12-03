#!/bin/bash
# Build the publishable challenge bundle (excludes challenges/secrets/).
set -e; cd "$(dirname "$0")"
cp gen_challenges.py pure_acd_kem.py pure_acd_params.py designs.py acd_model.py challenges/
(cd challenges && python3 -c "
import hashlib,glob
fs=sorted(f for f in glob.glob('*') if f not in ('MANIFEST.sha3','secrets'))
open('MANIFEST.sha3','w').write(''.join(f'{hashlib.sha3_256(open(f,\"rb\").read()).hexdigest()}  {f}\n' for f in fs))")
tar --exclude='challenges/secrets' --exclude='__pycache__' -czf acd_challenges_v0.tar.gz challenges
tar -tzf acd_challenges_v0.tar.gz | grep -q secrets && { echo "ERROR: secrets in bundle"; exit 1; }
ls -l acd_challenges_v0.tar.gz; tar -tzf acd_challenges_v0.tar.gz

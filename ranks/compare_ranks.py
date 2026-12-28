"""Compare PARI/GP output with the recorded bounds and field certifications.
Run from the directory containing ranks.json, results/ and certs/.
"""
import json
from pathlib import Path

rows=json.loads(Path("ranks.json").read_text())
if [r["a"] for r in rows]!=list(range(2,401)):
    raise ValueError("Incomplete table")
count=0
for r in rows:
    a=r["a"]
    cert=a<=200 and r["lower"]==2
    if cert!=r["certified_field"] or r["lower"]!=r["upper"]:
        raise ValueError(a)
    for kind in (["results","certs"] if cert else ["results"]):
        fresh=json.loads(Path(kind,f"{a}.json").read_text())
        if fresh["certified_field"]!=(kind=="certs"):
            raise ValueError((a,kind))
        for key in ["a","lower","upper","s","polynomial"]:
            if fresh[key]!=r[key]:
                raise ValueError((kind,a,key))
    count+=cert
print(len(rows),"matching rank intervals;",count,"certified field calculations.")

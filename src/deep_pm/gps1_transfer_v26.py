"""Transfer the preregistered VizieR cones to PScratch; interpretation runs on compute nodes."""
import json
import os
from pathlib import Path
from time import sleep
import requests

from .io import digest, save_json

MIRRORS=("https://vizier.cfa.harvard.edu","https://vizier.cds.unistra.fr")


def query(ra, dec, radius):
    return {"-source":"I/351/gps1_p","-c":f"{ra:.10f} {dec:+.10f}","-c.rd":str(radius),
            "-out.all":"1","-out.max":"100000"}


def run(folder):
    registration=folder/"private_gps1/registration.json"
    registered=json.loads(registration.read_text())
    dest=folder/"private_gps1_votables"
    dest.mkdir(exist_ok=True)
    radius=registered["radius_deg"]+registered["halo_deg"]
    with requests.Session() as client:
        for name,ra,dec in registered["fields"]:
            path=dest/(name+".xml")
            receipt=path.with_suffix(".json")
            params=query(ra,dec,radius)
            if receipt.exists():
                old=json.loads(receipt.read_text())
                if old["query"]!=params or digest(path)!=old["sha256"]:
                    raise ValueError("Different transferred cone")
                continue
            for mirror in MIRRORS:
                try:
                    r=client.get(mirror+"/viz-bin/votable",params=params,stream=True,timeout=(8,50))
                    with r:
                        r.raise_for_status()
                        draft=path.with_suffix(".part")
                        with draft.open("wb") as sink:
                            for chunk in r.iter_content(65536):
                                sink.write(chunk)
                    draft.replace(path)
                    save_json(receipt,dict(endpoint=mirror,query=params,sha256=digest(path),bytes=path.stat().st_size))
                    break
                except requests.RequestException:
                    continue
            sleep(.3)
    receipts=sorted(dest.glob("*.json"))
    save_json(dest/"transfer.json",dict(registration=digest(registration),requested=len(registered["fields"]),
              transferred=sum(f.name!="transfer.json" for f in receipts)))


if __name__=="__main__":
    if not os.getenv("SLURM_JOB_ID"):
        raise SystemExit("Submit a transfer allocation")
    run(Path(os.environ["PSCRATCH"])/"deep-proper-motion/v2.6")

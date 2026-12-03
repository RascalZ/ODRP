"""Retrieve the public GDSC release 8.5 compound sheet with the project's frozen SHA-256."""
from pathlib import Path
from urllib.request import urlopen
import hashlib

url = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/screened_compounds_rel_8.5.csv"
with urlopen(url, timeout=45) as source:
    data = source.read()
assert hashlib.sha256(data).hexdigest() == "d3cbb8b595980b36bf92d54af1da1dd995d2e2ce624c7cc70aacf2a754dce782"
Path(__file__).with_name("screened_compounds_rel_8.5.csv").write_bytes(data)
print(data[:400])


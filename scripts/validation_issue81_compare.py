"""Validation-only comparison of complete independent receipt payloads."""
import json
from pathlib import Path
import re
from hashlib import sha256

pattern = re.compile(r"(ISSUE13(?:_[A-Z]+)*_RECEIPT) (\{.*\})")
def receipts(path):
    data = {}
    for line in Path(path).read_text().splitlines():
        m = pattern.search(line)
        if not m:
            continue
        row = json.loads(m.group(2))
        case = row["case"]
        name = case["name"] if isinstance(case, dict) else case
        key = (m.group(1), name)
        assert key not in data, key
        row.pop("checkout", None)
        data[key] = row
    return data

base, candidate = receipts("baseline.log"), receipts("candidate.log")
assert len(base) == len(candidate) == 17, (len(base), len(candidate))
assert set(base) == set(candidate)
differences = []
streams, comparisons = 0, 0
for key, row in base.items():
    streams += len(row["streams"])
    comparisons += sum(len(stream["comparisons"]) for stream in row["streams"])
    assert all(stream["status"] == "pass" for stream in row["streams"])
    if row != candidate[key]:
        differences.append(key)
        print("ISSUE81_RECEIPT_DIFFERENCE", key, [name for name in row if row[name] != candidate[key].get(name)])
    else:
        print("ISSUE81_RECEIPT_IDENTITY", key, sha256(json.dumps(row,sort_keys=True).encode()).hexdigest())
assert streams == 34 and comparisons == 514, (streams, comparisons)
assert not differences, differences
before = set(json.loads(Path("baseline-nodeids.json").read_text()))
after = set(json.loads(Path("candidate-nodeids.json").read_text()))
assert not before - after, sorted(before - after)
print("ISSUE81_SUITE_IDENTITY", json.dumps({"cases":len(base),"streams":streams,"comparisons":comparisons,"original_tests":len(before),"candidate_tests":len(after),"added":len(after-before),"removed":len(before-after),"exact_receipts":True}))

"""Every textbook case (worked example or answered problem) must reproduce the book."""
import os
import pytest
from hydrohub.bookcases import all_cases
from hydrohub.bookcases.runner import evaluate

_CH = {int(x) for x in os.environ.get("HYDROHUB_CH", "").split(",") if x.strip()}   # optional chapter filter
CASES = [c for c in all_cases() if c.status == "TEST" and (not _CH or c.chapter in _CH)]


@pytest.mark.parametrize("case", CASES, ids=[c.id for c in CASES])
def test_book_case(case):
    r = evaluate(case)
    # BOOKERR = engine consistent with independent checks, printed book answer documented as inconsistent
    assert r["status"] in ("PASS", "BOOKERR"), r.get("rows") or r.get("details")

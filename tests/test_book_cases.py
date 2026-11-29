"""Every textbook case (worked example or answered problem) must reproduce the book."""
import pytest
from hydrohub.bookcases import all_cases
from hydrohub.bookcases.runner import evaluate

CASES = [c for c in all_cases() if c.status == "TEST"]


@pytest.mark.parametrize("case", CASES, ids=[c.id for c in CASES])
def test_book_case(case):
    r = evaluate(case)
    # BOOKERR = engine consistent with independent checks, printed book answer documented as inconsistent
    assert r["status"] in ("PASS", "BOOKERR"), r.get("rows") or r.get("details")

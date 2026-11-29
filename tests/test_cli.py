import json

from vlbi_pol_audit import cli


def test_selftest_writes_metadata(tmp_path):
    cli.main(["selftest", "--out", str(tmp_path), "--n-seeds", "30"])
    meta = json.loads((tmp_path / "run_metadata.json").read_text())
    assert meta["seed"] == 20261128 and meta["version"] and meta["estado"] == "ok"
    out = json.loads((tmp_path / "selftest.json").read_text())
    assert abs(out["nulo_z"]) < 4


def test_audit_failure_still_writes_metadata(tmp_path):
    import pytest
    with pytest.raises(SystemExit):
        cli.main(["audit", "--data", str(tmp_path / "vacio"), "--out", str(tmp_path / "o")])
    meta = json.loads((tmp_path / "o" / "run_metadata.json").read_text())
    assert meta["estado"].startswith("error")

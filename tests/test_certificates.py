import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import verify_zero_float as vzf


def test_c01_balanced_partition_and_rg():
    res = vzf.cert_c01_balanced_partition_and_rg()
    assert res["status"] == "PASS"
    assert res["checks"] >= 2100


def test_c02_li_yau_sanity():
    res = vzf.cert_c02_li_yau_sanity()
    assert res["status"] == "PASS"
    assert res["checks"] >= 45


def test_c03_paley_zygmund_and_osc_sanity():
    res = vzf.cert_c03_paley_zygmund_and_osc_sanity()
    assert res["status"] == "PASS"
    assert res["checks"] >= 45


def test_c04_u1_and_su2_two_regime_poisson():
    res = vzf.cert_c04_u1_and_su2_two_regime_poisson()
    assert res["status"] == "PASS"
    assert res["checks"] >= 250


def test_c05_antiferro_so3_and_so_odd():
    res = vzf.cert_c05_antiferro_so3_and_so_odd()
    assert res["status"] == "PASS"
    assert res["checks"] >= 120


def test_c06_ast_and_lean_axiom_audit():
    res = vzf.cert_c06_ast_and_lean_axiom_audit()
    assert res["status"] == "PASS"
    assert res["ast_audit"] == [0, 0, 0]
    assert res["lean_audited_theorems"] == 47


def test_cli_end_to_end():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "verify_zero_float.py")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert '"overall": "PASS_INTERVAL_AND_EXACT_Q"' in proc.stdout
    assert '"lean_audited_theorems": 47' in proc.stdout


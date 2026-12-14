"""End to end with the real LAMMPS: the ``lammps.run`` results collected into *httk-store*."""

import json
import shlex
from pathlib import Path

import pytest
import test_e2e

from conftest import DATA, LJ_LAST_ROW, lammps_command, requires_lammps
from httk import store
from httk.codes.lammps import parse_lammps_log

pytestmark = [requires_lammps, pytest.mark.slow]

_run_until_idle = test_e2e._run_until_idle
# The fixture, bound here so pytest finds it for this module's test.
installed_plugin = test_e2e.installed_plugin


def test_lammps_run_melts_lj_and_collects_a_run_only_record(
    tmp_path: Path, installed_plugin: None, capsys: pytest.CaptureFixture[str]
) -> None:
    from httk.core import DataRecord, Run
    from httk.core.cli import CLIContext
    from httk.workflow import Workspace
    from httk.workflow.registry import register_workspace
    from httk.workflow.scaffold import new_job
    from httk.workflow.workflow_cli import command

    workspace = Workspace.initialize(tmp_path / "workspace")
    workspace.set_setting("lammps.command", shlex.join(lammps_command() or ()))
    job = new_job(workspace, "lammps.run", inputs={"script": DATA / "lj.in"}, install=True)
    last = parse_lammps_log(_run_until_idle(workspace, job)).thermo[-1].last
    assert last.keys() == LJ_LAST_ROW.keys()
    assert list(last.values()) == pytest.approx(list(LJ_LAST_ROW.values()), abs=1e-6)

    register_workspace("lammps", str(workspace.root))
    database = tmp_path / "results.sqlite"
    arguments = ["collect", "--workspace", "lammps", "--into", str(database), "--id-base", "httk.test"]
    assert command([*arguments, "--no-id-ledger"], CLIContext("httk", tmp_path)) == 0
    report = json.loads(capsys.readouterr().out.splitlines()[0])
    assert report["run_only"] is True and report["outputs"] in ({}, []) and report["stored"]["run"]

    with store.Backend.sqlite(database) as backend:
        searcher = store.SqlStore(backend).searcher()
        runs = list(searcher.results(run=searcher.variable(Run)))
        searcher = store.SqlStore(backend).searcher()
        records = list(searcher.results(record=searcher.variable(DataRecord)))
    assert len(runs) == 1 and records == []

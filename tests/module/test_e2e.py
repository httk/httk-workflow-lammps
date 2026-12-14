"""End to end with the real LAMMPS: install, run, and collect the ``lammps.run`` workflow.

Runs only with a real LAMMPS (``HTTK_TEST_LAMMPS_COMMAND`` or ``lmp`` on PATH).
The workflow is installed as the ``httk_plugin.toml`` plugin of this repository,
as ``httk plugin install`` does, into the test's isolated data home.
"""

import shlex
import shutil
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest

from conftest import ARGON_POSCAR, ARGON_SCRIPT, REPO_ROOT, lammps_command, requires_lammps
from httk.codes.lammps import parse_lammps_log

pytestmark = [requires_lammps, pytest.mark.slow]


@pytest.fixture
def installed_plugin(tmp_path_factory: pytest.TempPathFactory) -> Iterator[None]:
    from httk.core.plugins import install_plugin
    from httk.workflow.packages import _reset_plugin_workflow_cache

    source = tmp_path_factory.mktemp("plugin-source") / "httk-workflow-lammps"
    shutil.copytree(REPO_ROOT / "workflows", source / "workflows", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copy2(REPO_ROOT / "httk_plugin.toml", source)
    install_plugin(source)
    _reset_plugin_workflow_cache()
    yield
    _reset_plugin_workflow_cache()


def _run_until_idle(workspace: Any, job: Any) -> Path:
    from httk.workflow import TaskManager
    from httk.workflow.collecting import job_records

    with TaskManager(workspace, heartbeat_interval=0.01) as manager:
        manager.run_until_idle(timeout=600.0)
    [record] = job_records(workspace, states=("succeeded", "failed"))
    assert (record.job_id, record.state) == (job.job_id, "succeeded"), record.failure
    (log,) = workspace.root.rglob("log.lammps")
    return log


def test_lammps_run_reads_a_structure_written_as_a_data_file(tmp_path: Path, installed_plugin: None) -> None:
    from httk.workflow import Workspace
    from httk.workflow.scaffold import new_job

    workspace = Workspace.initialize(tmp_path / "workspace")
    workspace.set_setting("lammps.command", shlex.join(lammps_command() or ()))
    (tmp_path / "in.lammps").write_text(ARGON_SCRIPT, encoding="utf-8")
    (tmp_path / "POSCAR").write_text(ARGON_POSCAR, encoding="utf-8")
    job = new_job(
        workspace,
        "lammps.run",
        inputs={"script": tmp_path / "in.lammps", "structure": tmp_path / "POSCAR"},
        install=True,
    )
    log = _run_until_idle(workspace, job)
    assert "  4 atoms" in log.read_text(encoding="utf-8")
    (table,) = parse_lammps_log(log).thermo
    # fcc argon near its LJ equilibrium: bound, about -0.08 eV per atom for 4 atoms (pe is not normalized)
    assert table.columns == ("Step", "PotEng", "Press") and -0.4 < table.last["PotEng"] < -0.2

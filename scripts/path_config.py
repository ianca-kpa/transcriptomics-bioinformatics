"""Read shared path values from configs/paths.sh."""

import subprocess
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parent.parent
CONFIG_FILE = PROJECT_DIR / "configs" / "paths.sh"
PATH_COMMANDS = {
    "BASEDIR": 'printf "%s" "$BASEDIR"',
    "PSICLASS_DIR": 'printf "%s" "$PSICLASS_DIR"',
    "MNTJULIP_DIR": 'printf "%s" "$MNTJULIP_DIR"',
}


def configured_path(name):
    command = PATH_COMMANDS.get(name)
    if command is None:
        raise ValueError("Unsupported path setting: {}".format(name))
    if not CONFIG_FILE.is_file():
        raise FileNotFoundError(
            "Path configuration not found: {}".format(CONFIG_FILE)
        )

    result = subprocess.run(
        ["bash", "-c", 'set -e; source "$1"; {}'.format(command),
         "bash", str(CONFIG_FILE)],
        check=True,
        capture_output=True,
        text=True,
    )
    value = result.stdout.strip()
    if not value:
        raise ValueError(
            "{} is empty in {}".format(name, CONFIG_FILE)
        )
    return Path(value).expanduser()

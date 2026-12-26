#!/bin/bash
set -euo pipefail
umask 077
cd "${w:?}"
exec 9<prepare.lock
flock -n 9
"${python:?}" -B "$drivers/seal.py"

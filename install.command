#!/bin/bash
set -e
exec /bin/bash "$(cd "$(dirname "$0")" && pwd)/scripts/bootstrap.sh" "$@"

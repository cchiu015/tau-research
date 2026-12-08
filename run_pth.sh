#!/bin/bash
# Prevent sleep (including lid close), run the job, then restore normal behavior
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Prevent sleep (including lid close), restore on exit
sudo pmset -a disablesleep 1
trap 'sudo pmset -a disablesleep 0' EXIT
cd "$DIR"
caffeinate -i sage computing_11th_powers.sage > out.log 2>&1
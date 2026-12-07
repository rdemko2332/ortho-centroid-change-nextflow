#!/usr/bin/env bash

set -euo pipefail

LC_ALL=C sort -T . $batchFiles > newDistances.tsv

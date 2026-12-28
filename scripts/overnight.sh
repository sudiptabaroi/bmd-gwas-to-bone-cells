#!/usr/bin/env bash
# Run step 5 unattended. Usage: bash scripts/overnight.sh path/to/downloaded_gene_lists
# Keeps the computer awake if it can, and restarts up to 5 times if the program is stopped. Finished traits are kept.
cd "$(dirname "$0")/.."; mkdir -p work; LOG=work/overnight.log
AWAKE=""; systemd-inhibit --what=idle:sleep true 2>/dev/null && AWAKE="systemd-inhibit --what=idle:sleep --why=scDRS"
for try in 1 2 3 4 5; do
  echo "--- attempt $try, $(date)" >> "$LOG"
  $AWAKE python -u scripts/05_trait_panel.py --gs "$1" 2>> work/overnight_messages.txt >> "$LOG"
  tail -1 "$LOG" | grep -q FINISHED && break
  echo "stopped early; continuing in 20 s" >> "$LOG"; sleep "${WAIT:-20}"
done

#!/bin/sh
cd "$(dirname "$0")/.." || exit 1
name="$1"; url="$2"
curl -sS "https://$url" 2>> "logs/err_$name.log" | gunzip -c 2>/dev/null | head -n 8000000 | gzip > "data/subsampled/$name.fastq.gz"
echo "$name terminado"

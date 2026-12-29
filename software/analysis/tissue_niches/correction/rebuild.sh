#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/.."
source env.sh
mkdir -p correction/{private,public}
for name in gut memory persistent target transfer figure;do
 python "correction/$name.py" >"correction/private/$name.log"
done
python -c "import qa_pdf;print(qa_pdf.audit('S44',qa_pdf.D/'output')[0])"

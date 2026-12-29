#!/usr/bin/env bash
python3 -c "import sys,sqlite3,numpy,scipy,openpyxl;print('Python',sys.version.split()[0],'sqlite',sqlite3.sqlite_version,'numpy',numpy.__version__,'scipy',scipy.__version__,'openpyxl',openpyxl.__version__)"
Rscript -e 'print(R.version.string);print(sapply(c("data.table","matrixStats","edgeR","limma"), function(x)as.character(packageVersion(x))))'

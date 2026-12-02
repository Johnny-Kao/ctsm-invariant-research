from pathlib import Path
import re,sys
p=Path(sys.argv[1])
s=p.read_text()
# Replace only history controls, leaving forcing and initial state intact.
s=re.sub(r"(?im)^\s*hist_(?:fincl\d+|fexcl\d+|mfilt|nhtfrq|empty_htapes)\s*=.*(?:\n[ \t]+['\"].*)*\n?", "", s)
p.write_text(s+"\nhist_empty_htapes = .true.\nhist_nhtfrq = -24\nhist_mfilt = 366\nhist_fincl1 = 'H2OSNO','SNOW_DEPTH','FSNO','TSOI','QSNOMELT','FSH','FSA'\n")

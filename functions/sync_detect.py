# Copies app/R/10_detect.R (and parse_pangaea_header from app/R/05_io.R) into functions/REE_functions.R.
# Run from the repository root after changing the detection code: python3 functions/sync_detect.py
import re
s = open("functions/REE_functions.R", encoding="utf-8").read()
det = open("app/R/10_detect.R", encoding="utf-8").read()
io = open("app/R/05_io.R", encoding="utf-8").read()
pph = io[io.index("parse_pangaea_header <- function(h) {"):io.index("#' Map column names to REE symbols")].rstrip() + "\n"
start = s.index("# >>> reading and column detection")
end = s.index("# <<< reading and column detection")
block = ('''# >>> reading and column detection: verbatim copy of app/R/10_detect.R (and parse_pangaea_header)
# so that the functions read files exactly as the app does. Update with functions/sync_detect.py.
.ree_detect <- local({
  REE <- c("La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu")
''' + pph + det + '''
  environment()
})
''')
open("functions/REE_functions.R", "w", encoding="utf-8").write(s[:start] + block + s[end:])
print("synced")

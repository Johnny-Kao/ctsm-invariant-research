from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
old="""                        h2osoi_liq = h2osoi_liq(c,j), &
                        dz = dz(c,j), &
                        burden = burden(c), &
                        wx = wx, &
                        td = td, &
                        bi = bi)"""
new="""                        h2osoi_liq = h2osoi_liq(c,j) / frac_sno_fluxes(c), &
                        dz = dz(c,j), &
                        burden = burden(c) / frac_sno_fluxes(c), &
                        wx = wx / frac_sno_fluxes(c), &
                        td = td, &
                        bi = bi)"""
assert s.count(old)==1
p.write_text(s.replace(old,new))

# Repeat the complete experiment with window scores rounded before calibration and testing.
from pathlib import Path
import os,subprocess,sys
p=Path(__file__).resolve();q=p.with_name('_rounded.py')
s=p.with_name('f2.py').read_text().replace('np.where(cnt>=m,abs(v),np.nan)','np.where(cnt>=m,np.round(abs(v),10),np.nan)').replace('F2_replicates','rounded_replicates').replace('S10.tsv','S10_precision.tsv')
q.write_text(s)
try:subprocess.run([sys.executable,str(q)],check=True)
finally:q.unlink()

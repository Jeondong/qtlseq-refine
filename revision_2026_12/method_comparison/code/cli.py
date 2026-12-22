"""Run upstream PyBSASeq unmodified in a fresh directory, with a seeded NumPy generator."""
from prepare import *
import os,runpy,hashlib
name=sys.argv[1];p=root/'code/PyBSASeq.py'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='60ce8407641371f8df074cae3dc27e25ef02c7b3199ec4ee8508c20f1bff608d'
if name.startswith('grid'):
 d=int(name[4:]);out=work/name;out.mkdir(exist_ok=True)
 code=np.arange((d+1)**2);code=np.tile(code,int(np.ceil(3000/len(code))))
 np.random.default_rng(725).shuffle(code)
 fields(code//(d+1),code%(d+1),d,(np.arange(len(code))+.5)*10000).to_csv(out/'bulks.tsv',sep='\t',index=False)
os.chdir(work/name)
assert not Path('Results').exists()
os.environ['MPLBACKEND']='Agg';np.random.seed(20261222)
sys.argv=[str(p),'-i','bulks.tsv','-b','20,20','-p','F2','-s','2000000,100000','-c','0,10,1','-v','0.01,0.01','-r','1000','--parent','ref']
print(sys.argv,flush=True)
runpy.run_path(str(p),run_name='__main__')

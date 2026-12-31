"""Synthetic integration test. All test data live inside a temporary directory."""
import hashlib,importlib.util,json,subprocess,sys,tempfile,unittest
from pathlib import Path
import export_sky as sk
import export_pair as pair
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('check_v230',ROOT/'check_v230.py')
validation=importlib.util.module_from_spec(spec)
spec.loader.exec_module(validation)

class DeliveryTests(unittest.TestCase):
    def test_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo=Path(tmp)
            stored=repo/'results/summary/v228/census'
            stored.mkdir(parents=True)
            baseline=repo/'results/plot_data/v229'
            baseline.mkdir(parents=True)
            sky=repo/'out'
            ids=np.arange(72)
            ra,dec=sk.hp.pix2ang(32,np.repeat([38,57,120],24),lonlat=True)
            a=pd.DataFrame(dict(physical_id=ids,r=np.repeat([18.2,21.5,22.4],24),ra_deg=ra,dec_deg=dec,
                        E=np.cos(ids),N=np.sin(ids),xiao_pm_e=1.1*np.cos(ids),xiao_pm_n=np.sin(ids)+.5))
            maps={}
            for sub,role in [('pair',''),('qso','QSO'),('galaxy','galaxy')]:
                dest=sky/sub
                dest.mkdir(parents=True)
                stem='sky32_pm' if role else 'paired_sky32_pm'
                table,_=sk.summarize(a,role) if role else pair.summarize(a)
                file=dest/(stem+'.csv.gz')
                table.to_csv(file,index=False,float_format='%.14g')
                (dest/(stem+'.json')).write_text(json.dumps(dict(data_sha256=hashlib.sha256(file.read_bytes()).hexdigest())))
                if role=='QSO':
                    pd.DataFrame(dict(cell=[38,57,120],spec=24,strict_held=24)).to_csv(stored/'sky32.csv.gz',index=False)
                    table[table.band.isin(['21','22'])].rename(columns={'medianE':'E','medianN':'N'}).assign(layer='all').to_csv(baseline/'03_geometry_sky_selection.csv.gz',index=False)
                if not role:
                    for _,r in table[table.band.isin(['21','22'])].iterrows():
                        k=maps.setdefault(r.band,{}).setdefault(int(r.cell),{'n':int(r.n)})
                        for c in 'EN':k[r.method+'_'+c]=r['median'+c]
                    subprocess.run([sys.executable,'-B',str(ROOT/'sky/build_gain.py'),str(file),str(sky/'paired_gain32.csv.gz')],check=True)
            validation.skycheck(repo,sky,maps)
            file=sky/'paired_gain32.csv.gz'
            corrupt=pd.read_csv(file,dtype={'band':str})
            corrupt.loc[0,'G2']+=1
            corrupt.to_csv(file,index=False)
            with self.assertRaises(ValueError):validation.skycheck(repo,sky,maps)

if __name__=='__main__':unittest.main()


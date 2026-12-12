"""Retrieve only versioned aggregate JSON and paper panels, never private Parquets."""
import argparse
import json
import re
import subprocess
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import shutil

def collect(repo,host,root,part):
    if not re.fullmatch('[a-zA-Z0-9_@.-]+',host) or not re.fullmatch('/[A-Za-z0-9_./-]+',root) or '..' in Path(root).parts:
        raise ValueError('Invalid host or workspace')
    products={
        'inventory':['inventory','galaxies_cg','dr3'],
        'training':['pilot','selection']+['fit_'+v+'_all' for v in ('static','dcr','joint','space')],
        'final':['paired','pm_endpoint','decision','power'],
        'conditions':['conditions'],'panels':['panels','transfer'],
        'release':['storage','opportunities','release','adopted/v2.8/adoption/assessment']+
           ['adopted/v2.8/adoption/science/'+n for n in ('held_motion','native','external','archive_and_seasons',
              'stationary_motion','faint_motion','control_rates','readback')]}
    figures={'conditions':['partial_colour','partial_magnitude'],'panels':['zenith_components','motion_response','standardized_sky',
          'colour_magnitude_APO_r','colour_magnitude_DECam_g','colour_magnitude_DECam_r'],
          'release':['ground_motion_trajectories']}
    files=[name+'.json' for name in products[part]]
    for stem in figures.get(part,[]):
        for ext in ['.png','.pdf']:
            files.append(('figures/' if part in ('panels','conditions') else 'adopted/v2.8/adoption/science/')+stem+ext)
    with TemporaryDirectory() as tmp:
        stage=Path(tmp)
        cmd=['ssh','-o','BatchMode=yes',host,'cd '+root+'/v2.9 && tar -cf - '+' '.join(files)]
        with subprocess.Popen(cmd,stdout=subprocess.PIPE) as remote:
            import tarfile
            with tarfile.open(fileobj=remote.stdout,mode='r|') as pack:
                for f in pack:
                    if not f.isfile() or f.name not in files or f.size>180*1024**2:
                        raise ValueError('Unexpected public product')
                    with (stage/Path(f.name).name).open('wb') as out:
                        shutil.copyfileobj(pack.extractfile(f),out)
            if remote.wait():
                raise RuntimeError('Remote export failed')
        dest={}
        for filename in files:
            p=stage/Path(filename).name
            if p.suffix=='.json':
                data=p.read_text()
                json.loads(data)
                if re.search(r'/pscratch/|/global/|/Users/|"(physical_id|detection_id|source_id|ground_id|token|password)"\s*:\s*"',data):
                    raise ValueError('Review required for '+filename)
                dest[p]=repo/'results/summary'/('v29_'+p.name)
            else:
                if part in ('panels','conditions') and sha256(p.read_bytes()).hexdigest()!=json.loads((stage/(part+'.json')).read_text())['files'][p.name]:
                    raise ValueError('Panel signature mismatch')
                dest[p]=repo/'figures/v29_production'/p.name
        if part=='release':
            manifest=json.loads((stage/'release.json').read_text())
            for name in files:
                rel=name.replace('adopted/','')
                if rel in manifest['science_digests']:
                    assert sha256((stage/Path(name).name).read_bytes()).hexdigest()==manifest['science_digests'][rel]
        for p,q in dest.items():
            q.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(p,q)
        print('Checked aggregate files',len(dest))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('host')
    parser.add_argument('root')
    parser.add_argument('part')
    a=parser.parse_args()
    collect(Path.cwd(),a.host,a.root,a.part)

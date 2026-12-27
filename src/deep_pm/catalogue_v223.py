"""Private read-only J/W/E0 catalogue. Entry = v2.23/release.json. No fitting or fallback."""
from pathlib import Path
import argparse, math, os
import duckdb
from .io import digest, read_summary
from .release_p0_v219 import RELEASE
from .alias_closure_v25 import literal

VIEWS={'all':'true','solved':"status='finite'",'joint':'primary_sample',
       'two':"main_joint and mode='joint_two_epoch'",'loose':'loose','stars':'high_quality',
       'motion':'key_id<0','unsolved':"status<>'finite'"}
J='v2.12/production'
AMEND='v2.9/adopted/v2.8/adoption'
ORIG='v2.7/main-production/origins'
EXTRAS="""pm_e as pmra,pm_n as pmdec,sqrt(ve) as pmra_error,sqrt(vn) as pmdec_error,
 cen/sqrt(ve*vn) as rho,ve-ind_e as common_e,vn-ind_n as common_n,
 if(ve is null,NULL,sqrt(greatest(0,(ve+vn+sqrt((ve-vn)^2+4*cen*cen))/2))) as major,
 if(ve is null,NULL,sqrt(greatest(0,(ve+vn-sqrt((ve-vn)^2+4*cen*cen))/2))) as minor,
 degrees(atan2(2*cen,ve-vn))/2 as pa_from_east_deg"""
def verified(path,sha):
    if not sha or digest(path)!=sha:raise ValueError('release dependency mismatch: '+path.name)
    return path

def region(ra1,ra2,d1,d2):
    if not (0<=ra1<=360 and 0<=ra2<=360 and -90<=d1<d2<=90 and ra1!=ra2):
        raise ValueError('expected degrees, distinct RA boundaries')
    op=' or ' if ra1>ra2 else ' and '
    return f'(ra_deg>=?{op}ra_deg<?) and dec_deg>=? and dec_deg'+('<=?' if d2==90 else '<?'),[ra1,ra2,d1,d2]

class Catalogue:
    def __init__(self,path):
        p=Path(path)
        if p.name!='release.json' or p.parent.name!='v2.23':raise ValueError('v2.23/release.json required')
        sig=p.with_suffix('.sha256').read_text().strip()
        self.meta=read_summary(verified(p,sig))
        self.b=p.parent.parent
        self.files=self.meta['files']
        if self.files['v2.12/release.json']!=RELEASE or self.meta['model']!='J/W/E0':raise ValueError('wrong calibration')
        for k in ('v2.12/release.json',AMEND+'/release.json',J+'/reference.json','v2.23/receipts/index.json'):
            verified(self.b/k,self.files[k])
        self.db=duckdb.connect()
        n=min(int(os.getenv('NCPU','8')),24)
        self.db.execute(f"set threads={n};set memory_limit='{max(1,min(36,int(1.7*n)))}GB';set preserve_insertion_order=false;set max_temp_directory_size='24GiB'")
        if os.getenv('TMPDIR'):self.db.execute('set temp_directory=?',[os.environ['TMPDIR']])
        self.fileset=[self.b/f'v2.23/index/{i:02}.parquet' for i in range(33)]
        if any(p.stat().st_size!=q['bytes'] for p,q in zip(self.fileset,self.meta['partitions'])):raise ValueError('truncated index')
        self.db.read_parquet([str(p) for p in self.fileset]).create_view('quality')
        self.db.execute('create temp view catalogue as select * exclude(bad),'+EXTRAS+' from quality')
        self.db.read_parquet(str(self.b/'v2.23/sky_catalogue.parquet')).create_view('sky')
    def close(self):self.db.close()
    def __enter__(self):return self
    def __exit__(self,*args):self.close()

    def query(self,kind='joint',bounds=None,physical_id=None,require=0):
        clause=VIEWS[kind]
        if not isinstance(require,int) or not 0<=require<=127:raise ValueError('mask outside 0–127')
        args=[require,require]
        clause+=' and (passes & ?)=?'
        if bounds is not None:
            box,params=region(*bounds)
            args+=params;clause+=' and '+box
        if physical_id is not None:
            clause+=' and physical_id=?';args.append(physical_id)
        return self.db.sql('select * from catalogue where '+clause,params=args)

    def details(self,rows):
        """For small extracts attach ordered members, signed J covariance and metadata by identity."""
        db=self.db
        db.register('selection223',rows)
        keys=db.sql('select distinct origin,key_id<0 as revised from selection223').fetchall()
        if not keys or len(keys)>512:raise ValueError('small nonempty sample only')
        files=self.files
        def bound(k):return str(verified(self.b/k,files[k]))
        regular=[o+'.parquet' for o,m in keys if not m]
        motion=any(m for o,m in keys)
        original=[]
        if regular:
            db.read_parquet([bound(ORIG+'/'+f) for f in regular]).create_view('original223',replace=True)
            original.append('select * from original223')
        if motion:
            if not db.sql("select count(*) from duckdb_databases() where database_name='changes223'").fetchone()[0]:
                db.execute(f"attach {literal(Path(bound(AMEND+'/amendments.duckdb')))} as changes223 (read_only)")
            original.append('select * from changes223.additions')
        delta=[bound(J+'/delta/'+f) for f in (regular+(['motion.parquet'] if motion else [])) if J+'/delta/'+f in files]
        if not delta:delta=[bound(J+'/delta/motion.parquet')]
        db.read_parquet(delta,union_by_name=True).create_view('delta223',replace=True)
        db.execute('create or replace temp view ground223 as '+' union all by name '.join(original))
        result=db.sql("""select q.*,o.owner as source_owner,o.ids,o.fit_ids,o.groups,o.lineage,o.fit_member_sha,
                o.native_flag_words,o.source_flags,o.source_checkpoint_sha,o.magnitude_source,o.mag_status,
                o.sdss_native_types,o.instruments,o.nsc_span_years,o.magnitude_error_median,
                j.cov4,j.sdss_var,j.nsc_var,j.floor_var,j.photometric_var,j.shared_reference_var,
                j.direct_coefficient_var,j.reference_coefficient_cross,j.colour_support,j.mag_support,
                if(q.status='finite',j.ra_deg,o.ra_deg) native_ra,if(q.status='finite',j.dec_deg,o.dec_deg) native_dec,
                j.pm_e native_e,j.pm_n native_n,o.reference_epoch native_epoch
             from selection223 q join ground223 o using(physical_id,origin) left join delta223 j using(physical_id)
             order by q.physical_id""").df()
        if len(result)!=len(rows) or not result.physical_id.is_unique:raise ValueError('identity mismatch')
        refs=read_summary(self.b/J/'reference.json')['components']
        result['reference_sha']=result.component.map({v['component']:v['sha'] for v in refs})
        return result

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('release',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--kind',choices=VIEWS,default='joint')
    ap.add_argument('--require',type=int,default=0)
    ap.add_argument('--box',nargs=4,type=float)
    ap.add_argument('--id')
    ap.add_argument('--details',action='store_true')
    a=ap.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):ap.error('use allocated resources')
    if not (a.id or a.box):ap.error('choose --id or --box')
    dest=a.out.resolve()
    if dest.exists() or Path(os.environ['PSCRATCH']).resolve() not in dest.parents:ap.error('new private PScratch output only')
    os.umask(0o077)
    with Catalogue(a.release) as cat:
        t=cat.query(a.kind,a.box,a.id,a.require)
        if a.details:cat.details(t.df()).to_parquet(dest,index=False)
        else:t.to_parquet(str(dest))
        print('rows',cat.db.read_parquet(str(dest)).count('*').fetchone()[0])
if __name__=='__main__':main()

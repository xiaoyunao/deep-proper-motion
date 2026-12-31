"""Omit deprecated alias columns from the unissued aggregate. Does not touch any input catalogue."""
from pathlib import Path
import csv,gzip,os,sys
def clean(path):
    with gzip.open(path,'rt',newline='') as f:
        data=list(csv.reader(f))
    col=data[0].index('axis')
    valid=[x for x in data if x[col] not in ('decam_secz','decam_gi_secz')]
    if len(valid)!=len(data):
        a=path.with_suffix('.tmp.gz')
        with gzip.open(a,'wt',newline='') as f:csv.writer(f,lineterminator='\n').writerows(valid)
        a.replace(path)
    print('old alias rows omitted',len(data)-len(valid))
if __name__=='__main__':clean(Path(sys.argv[1])/'02_zero_selection_trends.csv.gz')

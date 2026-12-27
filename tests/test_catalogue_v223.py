import importlib.util
import math
from pathlib import Path

import duckdb
import pytest
from deep_pm.catalogue_v223 import Catalogue,EXTRAS,region

def test_projection():
    con=duckdb.connect()
    con.execute("""create view f as select * from (values
        ('star',359.9,1,1.,-2.,1.,4.,0.,0.,1.,127,true),
        ('old',0.1,1,null,null,null,null,null,null,null,0,false),
        ('exact',0.2,1,null,null,null,null,null,null,null,1,false))
        t(physical_id,ra_deg,dec_deg,pm_e,pm_n,ve,vn,cen,ind_e,ind_n,passes,primary_sample)""")
    con.execute("create view catalogue as select *,"+EXTRAS+" from f")
    cat=Catalogue.__new__(Catalogue)
    cat.db=con
    assert cat.query('all',(359.9,.2,1,2)).count('*').fetchone()==(2,)
    assert cat.query('joint',require=2).project('pmra,pmdec,major,minor').fetchone()==(1,-2,2,1)
    assert cat.query('all',physical_id='old').project('major,minor').fetchone()==(None,None)
    with pytest.raises(ValueError):cat.query('joint',require=256)
    with pytest.raises(ValueError):region(1,3,2,1)
    con.close()

def test_limits():
    spec=importlib.util.spec_from_file_location("budget",Path(__file__).parents[1]/'scripts/v223-submit.py')
    b=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b)
    assert b.within(3.,0.,0.,.05,pilot=True)
    assert not b.within(3.,0.,0.,.051,pilot=True)
    assert not b.within(3.,2.2,.1,.2)
    assert b.within(3.,2.2,.1,.2,True)
    for k in [-.1,float('nan'),float('inf')]:assert not b.within(3.,k,.1,.02)

def test_covariance():
    from deep_pm.accept_checks_v223 import covariance
    import numpy as np
    x=np.eye(4)[None,...]
    assert covariance(x)==(1,0,0)
    x[0,0,1]=5
    with pytest.raises(AssertionError):covariance(x)
    x[0,1,0]=5
    with pytest.raises(AssertionError):covariance(x)

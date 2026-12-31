"""Trace the 191 failed early visits back to individual eligibility inputs. No second intervention."""
import attr_flags as f
if __name__ == '__main__':
    z=f.pd.read_parquet(f.a/'early.parquet')
    u=z[(z.quad=='onlyX')&(z.first_reason=='SINGLE_NSC')&(z.cause=='time_or_position')].copy()
    assert len(u)==140 and u.no_position.sum()==191
    entries,_=f.registry(f.b/'v2.4/joint')
    f.reg={e['core']:e for e in entries}
    f.components=f.context(f.b)[0]
    with f.mp.get_context('fork').Pool(4) as pool:
        t=f.pd.DataFrame([w for r in pool.imap_unordered(f.one,u.groupby('core')) for w in r])
    assert set(t.external)==set(u.external) and len(t)==len(u)
    assert t.total.sum()==191==t.no_position.sum()
    labels=['bad_time','bad_xy','missing_sigma','finite_nonpositive_sigma']
    out=f.pd.DataFrame(dict(rows=t[labels].sum(),sources=(t[labels]>0).sum()))
    print(out)
    out.rename_axis('failure').to_csv(f.pub/'01_attrition_components.csv')

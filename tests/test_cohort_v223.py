"""Synthetic private roots. Test the alias decisions without running disposal."""
from pathlib import Path
import pytest
from deep_pm import facade_v223 as wrapped, cohort_v223 as joint, auxsafe_v223 as orig
from deep_pm.accept_guard_v223 import Refused


def test_wrapper_identity(tmp_path):
    b=tmp_path.resolve()
    path=b/wrapped.REL
    path.parent.mkdir(parents=True)
    path.write_bytes(b'isolated fake test file')
    facade=b/'v2.9'/'adopted'/'v2.5'
    facade.parent.mkdir(parents=True)
    facade.symlink_to(b/'v2.5',target_is_directory=True)
    assert wrapped.facade(b,facade,b/'v2.5')['ino']==facade.lstat().st_ino
    unauthorized=b/'other'
    unauthorized.symlink_to(b/'v2.5',target_is_directory=True)
    with pytest.raises(Refused):
        wrapped.facade(b,unauthorized,b/'v2.5')
    with pytest.raises(Refused):
        wrapped.facade(b,facade,path.parent)
    alias=b/'other-hardlink'
    import os
    os.link(path,alias)
    with pytest.raises(Refused):
        wrapped.facade(b,facade,b/'v2.5')


def test_projection_parent_sets(tmp_path,monkeypatch):
    b=tmp_path.resolve()
    monkeypatch.setattr(joint.g,'dependencies',lambda *args:{})
    monkeypatch.setattr(joint.aux,'bindings',lambda *args:{})
    for dest in [b,b.parent,b/orig.DIR,b/orig.NAMES[0],b/orig.NAMES[-1],b/'another',b/orig.LABEL]:
        aliases=[['record',str(dest)]]
        registry={k:dict(root=str(b),parts=[dict(aliases=aliases)]) for k in ('scratch','home')}
        try:
            orig.clear_alias(b,dest)
        except Refused:
            with pytest.raises(Refused):
                joint.aux_graph(b,registry)
        else:
            assert joint.aux_graph(b,registry)=={}


def test_joint_rejects_duplicate_groups(tmp_path):
    with pytest.raises(Refused):
        joint.main(tmp_path,tmp_path,'test',['keys','keys'])

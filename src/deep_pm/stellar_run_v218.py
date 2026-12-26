"""Single small allocation. Isolate reference, replay and science heaps."""
from . import stellar_fit_v218 as replay, stellar_field_v218 as field, stellar_final_v218 as final


def run():
    for f,args in [(field.run,()),(replay.run,(tuple(replay.ROOTS),)),(final.run,(tuple(replay.ROOTS),))]:
        p=replay.old.get_context('fork').Process(target=f,args=args)
        p.start()
        p.join()
        if p.exitcode:raise RuntimeError(f'{f.__module__} failed: {p.exitcode}')


if __name__=='__main__':run()

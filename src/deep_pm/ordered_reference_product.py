"""Parallel Schur matrix product with the native summation order on both physical indices."""
import numpy as np
from numba import njit, prange


@njit(cache=True)
def group_rows(ptr, groups, ng):
    """Index observations by group, preserving the original source and row order."""
    if len(groups) > np.iinfo(np.int32).max or len(ptr)-1 > np.iinfo(np.int32).max:
        raise ValueError("Too many rows for a 32-bit observation index")
    offsets = np.zeros(ng+1, dtype=np.int64)
    for group in groups:
        offsets[group+1] += 1
    for g in range(ng):
        offsets[g+1] += offsets[g]
    cursor = offsets[:-1].copy()
    obs = np.empty(len(groups), dtype=np.int32)
    source = np.empty(len(groups), dtype=np.int32)
    for s in range(len(ptr)-1):
        for i in range(ptr[s], ptr[s+1]):
            g = groups[i]
            k = cursor[g]
            obs[k] = i
            source[k] = s
            cursor[g] += 1
    return offsets, obs, source


@njit(parallel=True, cache=True)
def group_weights(obs, weights):
    ordered = np.empty_like(weights)
    for k in prange(len(obs)):
        i = obs[k]
        for j in range(3):
            ordered[k,j] = weights[i,j]
    return ordered


@njit(parallel=True, cache=True)
def product(ptr, groups, weights, ai, boot, z, offsets, sources, ordered, cuts):
    # A source's inner sum uses its original observation sequence.
    centres = np.empty((len(ptr)-1, 2))
    for s in prange(len(ptr)-1):
        bx = 0.
        by = 0.
        for i in range(ptr[s],ptr[s+1]):
            g = groups[i]
            u,v,t = weights[i]
            x,y = z[g]
            bx += u*x+v*y
            by += v*x+t*y
        aa,ab,bb = ai[s]
        centres[s,0] = aa*bx+ab*by
        centres[s,1] = ab*bx+bb*by
    # Each group has one writer. Stable indices preserve every addition in its sum.
    result = np.zeros((len(offsets)-1,2))
    for block in prange(len(cuts)-1):
        for g in range(cuts[block],cuts[block+1]):
            east = 0.
            north = 0.
            for k in range(offsets[g],offsets[g+1]):
                s = sources[k]
                x = z[g,0]-centres[s,0]
                y = z[g,1]-centres[s,1]
                u,v,t = ordered[k]
                east += boot[s]*(u*x+v*y)
                north += boot[s]*(v*x+t*y)
            result[g,0] = east
            result[g,1] = north
    return result


def group_cuts(offsets, threads):
    target = np.linspace(0, offsets[-1], 8*threads+1).astype(np.int64)
    return np.unique(np.r_[0, np.searchsorted(offsets, target), len(offsets)-1])

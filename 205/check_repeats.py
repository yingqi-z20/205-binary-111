"""Independent checks for repeats.cpp, using only Python modular powers."""
import argparse
from itertools import product
from pathlib import Path
from subprocess import check_output

if not __debug__:
    raise RuntimeError("Run without -O")
K = 512
mask = (1 << K) - 1
ROOT = Path(__file__).resolve().parent


def unpack(row):
    pairs = (kv.split('=') for kv in row.split())
    result = {}
    for key, value in pairs:
        if key in ('infinite', 'finite'):
            result[key] = tuple(map(int, value.split(',')))
        elif key != 'elapsed':
            result[key] = int(value)
    return result


def hit(y):
    z = y & (y >> 1) & (y >> 2)
    return (z & -z).bit_length() - 1


def spell(h, d, s, flip):
    # Extend the actual bit string, without a modular inverse.
    u = s
    for i in range(h, K):
        u |= (((u >> (i-d)) ^ flip) & 1) << i
    return u


def word(u, j, w):
    return u if not j else ((u % (1 << j)) + (w << j)) & mask


def peak(v, q):
    largest = -1
    while True:
        mod = 1 << (v+K)
        p = hit(205 * pow(3, q << v, mod) % mod >> v)
        assert p >= 0
        largest = max(largest, p)
        if v < 125 or p <= v:
            return largest
        v += 1


def check_max(row, which):
    p, h, d, s, j, w = row[which]
    if p == -1:
        assert row['periods' if which == 'infinite' else 'words'] == 0
        return
    k, v, flip = row['k'], row['v'], row['flip']
    assert 1 <= d <= h <= k and 0 < s < 2**h and s%2 == 1
    u = spell(h, d, s, flip)
    if which == 'finite':
        assert w.bit_length() == k-h and j >= 43-k+h
        assert peak(v, u) >= j
        if w:
            assert (w ^ (u >> j)) & 1
        else:
            assert (u >> (j-1)) & 1
    else:
        assert j == w == 0
    assert peak(v, word(u, j, w)) == p


def small(k, v, cap, flip):
    a = dict(seeds=0, periods=0, cuts=0, words=0,
             infinite=(-1,0,0,0,0,0), finite=(-1,0,0,0,0,0))
    for h in range(1, k+1):
        t = k-h
        for s in range(1, min(cap, 1 << h), 2):
            mod = 1 << (v+h+2)
            if hit(205*pow(3, s << v, mod) % mod >> v) >= 0:
                continue
            a['seeds'] += 1
            for d in range(1, h+1):
                u = spell(h, d, s, flip)
                p = peak(v, u)
                a['periods'] += 1
                if p > a['infinite'][0]:
                    a['infinite'] = p,h,d,s,0,0
                for j in range(43-t, p+1):
                    used = False
                    for w in range(1 << t):
                        candidate = word(u, j, w)
                        if candidate.bit_length() != j+t:
                            continue
                        if t and not ((u ^ candidate) >> j) & 1:
                            continue
                        used = True
                        at = peak(v, candidate)
                        a['words'] += 1
                        if at > a['finite'][0]:
                            a['finite'] = at,h,d,s,j,w
                    a['cuts'] += used
    return a


def compare(program):
    for v, cap in [(1, 63), (2, 44), (3, 47), (11, 61), (125, 57)]:
        k = 7
        ref = [small(k, v, cap, flip) for flip in range(2)]
        for fast in range(2):
            cmd = [str(program.resolve()), str(k), str(v), str(v), str(cap), str(fast)]
            rows = check_output(cmd, text=True).splitlines()
            assert len(rows) == 2
            for flip, line in enumerate(rows):
                actual = unpack(line)
                for field, expected in ref[flip].items():
                    assert actual[field] == expected, (v,flip,fast,field,actual[field],expected)
    print('small integer comparison passed')


def complexity():
    # Every possible small input, including constant words. Check the
    # finite-word bounds separately from all arithmetic calculations.
    for n in range(2, 12):
        for x in product((0,1), repeat=n):
            for y in [x,tuple(a^b for a,b in zip(x,x[1:]))]:
                p = [len({y[i:i+k] for i in range(len(y)+1-k)}) for k in range(len(y)+1)]
                for l,b in enumerate(p):
                    if b == len(y)-l+1:
                        assert all(a >= min(k+1,b,len(y)+1-k) for k,a in enumerate(p))
    print('finite word checks passed')


def logs(complete):
    values = [unpack(line) for line in (ROOT/'repeats.log').read_text().splitlines()]
    if complete:
        assert len(values) == 250
    for i, row in enumerate(values):
        assert (row['v'], row['flip']) == (1+i//2, i%2)
        assert row['k']==24 and row['cap']==1<<24 and row['fast']==1
        assert row['seeds'] <= row['periods'] and row['cuts'] <= row['words']
        assert row['infinite'][0] < 323-23
        if i%2 == 1:
            assert row['seeds'] == values[i-1]['seeds']
            assert row['periods'] == values[i-1]['periods']
        check_max(row, 'infinite')
        check_max(row, 'finite')
    for flip in [0,1]:
        g = [r for r in values if r['flip']==flip]
        if g:
            print('flip', flip, 'rows', len(g),
                  {k:sum(r[k] for r in g) for k in ('seeds','periods','cuts','words','full')},
                  *(max((r[z][0],r['v'],r[z][1:]) for r in g) for z in ('infinite','finite')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--program', type=Path)
    parser.add_argument('--complete', action='store_true')
    parser.add_argument('--logs-only', action='store_true')
    opt = parser.parse_args()
    if not opt.logs_only:
        complexity()
    if opt.program:
        compare(opt.program)
    logs(opt.complete)

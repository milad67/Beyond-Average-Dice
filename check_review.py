"""Check the v10.5 manuscript against the released scores. Run without -O."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D
from pathlib import Path

if not __debug__:
    raise RuntimeError('Enable assertions to run the checks.')


def rows(name):
    with Path(__file__).resolve().parent.joinpath(name + '.csv').open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def key(r):
    return r['source'], r['BraTS'], r['configuration']


ops = [r for r in rows('protocol_review') if r['analysis'] == 'operator']
assert len(ops) == 42 and len({r['source'] for r in ops}) == 16
assert sum(r['same_cases'] == 'yes' for r in ops) == 1
assert not any(all(r[c] == 'yes' for c in list(r)[7:13]) for r in ops)
print('Operator comparisons with all recorded matches documented: 0/42')

masks = {format(i, '04b') for i in range(1, 16)}
profiles = defaultdict(dict)
for r in rows('subsets'):
    mask = ''.join(r[c] for c in ('FLAIR', 'T1', 'T1ce', 'T2'))
    assert mask not in profiles[key(r)]
    profiles[key(r)][mask] = D(r['ET'])
assert len(profiles) == 112 and all(set(p) == masks for p in profiles.values())
main = [r for r in rows('profiles') if r['region'] == 'ET' and r['stratum'] == 'main']
differences = []
for r in main:
    p = profiles[key(r)]
    loss = p['1111'] - p['1101']
    mean = sum(p[m[:2] + '1' + m[3]] - p[m] for m in masks if m[2] == '0') / 7
    assert abs(mean - D(r['marginal_T1ce'])) <= D('0.00051')
    assert abs(loss - D(r['drop_T1ce'])) <= D('0.00051')
    differences.append(mean - loss)
positive = [d for d in differences if d > 0]
assert (len(positive), len(main)) == (36, 38)
print('ET T1ce C > L: 36/38, range %.2f to %.2f' % (min(positive), max(positive)))

cells = defaultdict(dict)
info = {int(r['pair']): r for r in rows('Paired/Analysis/expanded_results')}
for r in rows('Paired/Analysis/expanded_cells_ET'):
    i = int(r['pair'])
    assert r['FNCT'] not in cells[i]
    cells[i][r['FNCT']] = (D(r['base_ET']), D(r['variant_ET']))
assert len(cells) == 54 and cells.keys() == info.keys()
assert all(set(t) == masks for t in cells.values())
groups = defaultdict(list)
increase = {}
for i, t in cells.items():
    groups[tuple(t[m][0] for m in sorted(masks))].append(i)
    gain = {m: v - u for m, (u, v) in t.items()}
    if min(gain.values()) > 0:
        increase[i] = gain['1111'] - gain['1101']  # negative of A
        assert increase[i] == D(info[i]['increase'])


def subset(ids, expected):
    gains = ids.intersection(increase)
    larger = {i for i in gains if increase[i] > 0}
    assert (len(ids), len(gains), len(larger)) == expected
    print('Comparisons, gains on all sets, larger penalties:', *expected)
    return larger


def reports(ids):
    return {info[i]['source'] for i in ids}


assert len(reports(cells)) == 19
events = subset(set(cells), (54, 25, 10))
assert info[42]['reference'] == 'HeMIS-style U-Net'
subset(set(cells) - {42}, (53, 24, 10))
unique = subset({v[0] for v in groups.values() if len(v) == 1}, (26, 11, 3))
assert len(reports(unique)) == 2
assert sorted(increase[i] for i in unique) == list(map(D, ['0.10', '0.36', '0.36']))
large = [v for v in groups.values() for i in v if i in events and increase[i] > 1]
assert len(large) == 4 and all(len(v) > 1 for v in large)
assert sum(len(reports(v)) > 1 for v in large) == 3
assert [reports(v) for v in large if len(reports(v)) == 1] == [{'S083'}]
print('Increases >1 among gains: 3 across reports and 1 within MESG-Net')
status = rows('report_status')
assert len(status) == len({r['source'] for r in status}) == 77
assert sum(bool(r['core_id']) for r in status) == 66
for col, data in [('main_profiles_38', main), ('primary_pairs_54', info.values())]:
    assert Counter('emrm' if r['source']=='emapp' else r['source'] for r in data) == Counter({r['source']: int(r[col]) for r in status if int(r[col])})

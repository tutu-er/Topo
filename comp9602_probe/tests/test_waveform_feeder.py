"""Confirm the physical interpretation and the independent history/AC checks."""
from copy import deepcopy
from itertools import product

import numpy as np
import pytest

from waveform.feeder import check_histories, decide, replay
from waveform.model import siblings
from waveform.solve import solve
from waveform.study import export


@pytest.fixture(scope='module')
def records():
    return check_histories()


@pytest.fixture(scope='module')
def plan():
    return solve(siblings())['plan']


def test_history_vertices_scores_and_limits(records):
    assert [x['calibration_mohm'] for x in records]==[0,6]
    for r in records:
        h,s = r['history'],r['screen']
        assert len(h['corners'])==28
        assert {v['map'] for v in h['corners']}==set(range(4))
        assert min(v['slack'] for v in h['corners'])>4
        assert len(s['corners'])==8
        assert s['band'][0]<s['min_pu']<s['max_pu']<s['band'][1]
        assert all(x['kva_pu']<1 and x['room'] and x['capacity'] for x in s['corners'])
    checked = check_histories(records)
    for x,y in zip(records,checked,strict=True):
        assert x['history']['slack']==y['history']['slack']


def test_mislabelled_history_witness_is_rejected(records):
    saved = deepcopy(records)
    saved[0]['history']['corners'][0]['parameters'][:] = 0.
    with pytest.raises(AssertionError):
        check_histories(saved)


def test_deterministic_decisions_at_outer_extremes(plan):
    p = siblings()
    for i,g in enumerate(p.lines):
        batch = [(t*p.old[0]+c*p.old[1]+r*g)@plan['u']
                 for t,c,r in product((0,15),(0,15),(1,4))]
        assert all(decide(plan,np.array(batch),p)==i)


def test_abstain_on_a_cycle():
    p = siblings()
    # 0 beats 1, 1 beats 2, 2 beats 0, and all beat 3.
    votes = [1,-1,1,1,1,1]
    plan = dict(filters=[dict(coin=False,normal=np.ones((2,2)),threshold=-v) for v in votes])
    assert decide(plan,np.zeros((1,2,2)),p)[0]==-1


def test_ac_common_stream_and_pairing(plan):
    result = replay(dict(first=plan,second=plan),128)
    assert len(result['cards'])==4
    for card in result['cards']:
        assert card['truth']['truth_in_set']
        a,b = card['methods'].values()
        assert a['picks']==b['picks']
        assert a['wrong']+a['correct']+a['undecided']==128
        assert a['correct']>100
        np.testing.assert_array_equal(a['commands_kw'][:2],-a['commands_kw'][2:])
        assert all(z['ok'] for z in a['checks'])


def test_generated_table_integrity(plan,tmp_path):
    row = dict.fromkeys(('share_A','correlation','lower','upper','iterations','gap',
                         'trials','ac_worst','ac_average','undecided'),0)
    row.update(mode='joint',counts=[0]*4)
    data = [dict(samples=1800,laterals=3,
                 solution=dict(mode='joint',plan=plan,trace=[dict(round=1)]))]
    export(tmp_path,dict(table=[row]),data)
    export(tmp_path,dict(table=[row]),data,verify=True)
    (tmp_path/'commands.csv').write_text('0')
    with pytest.raises(ValueError,match='Wrong commands.csv'):
        export(tmp_path,dict(table=[row]),data,verify=True)

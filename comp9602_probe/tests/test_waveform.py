"""Model identities, optimal prices, and failure modes of probe design."""
from dataclasses import replace
from itertools import product
from math import sqrt

import numpy as np
import pytest
from scipy.special import ndtr

from waveform.check import checked, dual, feasible
from waveform.normal import Q, gaussian
from waveform.model import Channel, Panel, factor, siblings
from waveform.prices import angle_bound, equilibrium, frozen_commands
from waveform.reference import compare
from waveform.solve import MODES, solve


@pytest.fixture(scope='module')
def designs():
    return {mode:solve(siblings(),mode) for mode in MODES}


def test_three_laterals_response():
    p = siblings()
    assert p.actuators==(0,2) and p.meters==(1,2)
    assert p.groups==((),(0,1),(0,2),(1,2))
    np.testing.assert_array_equal(p.old, [np.ones((2,2)),[[0,0],[0,1]]])
    np.testing.assert_array_equal(p.lines, [[[0,0],[0,0]],[[1,0],[0,0]],[[0,0],[1,1]],[[0,1],[0,1]]])
    np.testing.assert_allclose(p.whitener@(np.eye(2)+1)@p.whitener.T,np.eye(2),atol=1.e-12)


def test_every_single_direction_has_a_blind_map():
    p = siblings()
    for a,b in [*product(range(-5,6),repeat=2),(.2,-.23),(1.e-9,1.e-7)]:
        if a==b==0:
            continue
        v = [a,b]
        if abs(b)<=abs(a+b):
            alt = p.lines[3]-b/(a+b)*p.old[0]
        else:
            alt = p.lines[2]-(a+b)/b*p.old[1]
        np.testing.assert_allclose(alt@v,0,atol=1.e-12)


def test_balance_and_orthogonal():
    p = siblings()
    c = Channel(p)
    u = np.array([[1,0],[-1,0]])/sqrt(2)
    assert c.assess(u)['upper']>=.5
    r = c.assess(np.eye(2)/sqrt(2))
    d = [f['separation']**2/p.kappa for f in r['filters']]
    np.testing.assert_allclose(d,[2/7,2/7,1/7,1.,4/7,4/7],atol=1.e-12)


def test_rotation_leaves_every_restricted_distance_unchanged():
    p = siblings(4)
    c = Channel(p)
    rng = np.random.default_rng(37)
    u = factor(rng.normal(size=(3,3)))
    v = np.linalg.qr(rng.normal(size=(3,3)))[0]
    np.testing.assert_allclose(c.assess(u)['sums'],c.assess(u@v)['sums'],atol=1.e-8)


def test_worst_resistance_refits_and_filter_extremes(designs):
    p = siblings()
    c = Channel(p)
    for r in designs.values():
        plan = r['plan']
        for f in plan['filters']:
            pair = f['pair']
            w = f['normal']
            distance = np.sqrt(np.sum(c.matrix_cost(pair,f['parameters'])*plan['X']))
            assert abs(f['separation']-distance)<1.e-9
            corners = product(*([(-15.,15.)]*c.no+[(1.,4.)]*(len(f['parameters'])-c.no)))
            least = min(np.sum(w*(c.matrix(pair,z)@plan['u'])) for z in corners)
            assert abs(least/f['sd']-distance)<1.e-9


@pytest.mark.parametrize('mode,reference', [('base',.06901084),('profiles',.05416070),
                                             ('thresholds',.05258647),('joint',.03598784)])
def test_four_way_comparison(mode,reference,designs):
    p = siblings()
    r = designs[mode]
    assert r['status']=='gap' and r['upper']-r['lower']<=r['tol']
    a = checked(p,r,8)
    assert a['gap']<2.e-8 and abs(a['upper']-reference)<2.e-8
    assert .9999<a['energy']<=1
    assert (a['lower']<.05)==(mode=='joint')
    assert np.all(np.diff([x['lower'] for x in r['trace']])>=0)
    assert np.all(np.diff([x['upper'] for x in r['trace']])<=0)


def test_competition_for_margin(designs):
    r = designs['joint']
    p = r['plan']
    assert np.ptp(p['sums'])<2.e-8
    prices = dict((code[1],mult) for code,mult in r['certificate'] if code[0]=='risk')
    for f in p['filters']:
        i,j = f['pair']
        d = f['separation']
        assert abs(f['margins'][0]-d/2-np.log(prices[i]/prices[j])/d)<.002
    assert p['X'][0,1]<0 and np.linalg.det(p['X'])>.1


def test_sequential_thresholds_and_value_of_energy(designs):
    prices = equilibrium(designs['joint'])
    np.testing.assert_allclose(prices['matrix'],np.eye(2)*.082917,atol=1.e-6)
    alt = frozen_commands(siblings(),designs['profiles']['plan'],8)
    assert designs['joint']['upper']<alt['lower']<alt['upper']<.05
    assert .05<designs['profiles']['lower']
    assert .0376593<alt['lower']<.0376594 and alt['upper']-alt['lower']<1.e-8
    with pytest.raises(ValueError,match='certified range'):
        frozen_commands(siblings(),designs['profiles']['plan'],.01)


def test_full_design_must_have_negative_cross_term(designs):
    cert = angle_bound(designs['thresholds'],8)
    assert -.0181<cert['max_cross'][0]<=cert['max_cross'][1]<-.018
    low,slope = cert['intercept'][0],cert['slope'][1]
    assert low-.018*slope>.05
    for r in designs.values():
        t = r['plan']['X'][0,1]
        assert t<=0 and r['upper']>=low+slope*t
    with pytest.raises(ValueError,match='freely optimized'):
        angle_bound(designs['base'],8)


def test_no_line_and_screening_limits():
    p = replace(siblings(),floor=0.)
    assert min(Channel(p).assess(np.eye(2)/sqrt(2))['sums'])>=.5
    assert checked(p,solve(p))['lower']>1.4999999
    with pytest.raises(ValueError):
        Panel(3,(0,1),(1,),((0,1),(0,1)))
    with pytest.raises(ValueError):
        siblings(3,0)


def test_unconverged_not_misreported():
    r = solve(siblings(),iterations=1)
    assert r['status']=='limit' and r['upper']-r['lower']>r['tol']


def test_bad_certificates_refused(designs):
    r = designs['joint']
    with pytest.raises(ValueError):
        dual(siblings(),'joint',[(('risk',0),-1)],15)
    with pytest.raises(ValueError):
        dual(siblings(),'joint',r['certificate'],.01)
    with pytest.raises(ValueError):
        feasible(siblings(),'joint',dict(r['plan'],u=r['plan']['u']*1.01))
    with pytest.raises(ValueError):
        feasible(siblings(),'thresholds',r['plan'])


def test_density_enclosures():
    for x in [0.,.5,1.,2.,3.5,7.,8.]:
        tail,lo,hi = gaussian(int(x*Q))
        assert 0<=lo<=hi and abs(float(tail)-ndtr(-x))<1.e-15
        assert abs(float(lo)-np.exp(-.5*x*x)/np.sqrt(2*np.pi))<1.e-15


def test_independent_filter_sdp(designs):
    r = compare(siblings(),'joint')
    assert abs(r['estimate']-designs['joint']['upper'])<2.e-7


def test_extra_lateral_needs_no_template():
    p = siblings(4)
    r = solve(p)
    assert len(p.groups)==11 and len(p.pairs)==55
    assert r['status']=='gap' and .05639<checked(p,r)['lower']<.05640

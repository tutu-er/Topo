"""Run, verify or reproduce the single waveform study. See README.md."""
from argparse import ArgumentParser
import csv
import gzip
from hashlib import sha256
from importlib import metadata
from io import StringIO
import json
from pathlib import Path
import platform
import sys
from time import perf_counter
from traceback import format_exc

import numpy as np
from scipy.optimize._highspy._core import _Highs
from threadpoolctl import threadpool_info, threadpool_limits

from prepare import HERE, check_vendor
from probe.model import to_json
from .check import checked
from .feeder import INNER, check_histories, replay
from .model import READINGS, siblings, require
from .reference import compare
from .solve import MODES, solve

RATES = (1200,1500,1800,2100,2400)
EXTRA = (1800,2100)
GAP = 1.e-8
FIELDS = ('model','solve','normal','check','feeder','reference','study')


def sources():
    paths = [HERE/s for s in ['requirements.txt','config.json','prepare.py','source_lock.json',
                              'box_check.py','waveform/PROTOCOL.md']]
    paths += sorted((HERE/'probe').glob('*.py'))
    paths += [HERE/'waveform'/(s+'.py') for s in FIELDS]
    return {p.relative_to(HERE).as_posix():sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
            for p in paths}


def software():
    packages = [s.split('==')[0] for s in (HERE/'requirements.txt').read_text().splitlines() if s]
    return dict(locked=check_vendor(), hash_lf=sources(),python=sys.version,os=platform.platform(),
                highs=_Highs().version(),versions={p:metadata.version(p) for p in packages},
                threads=[(p['internal_api'],p['num_threads']) for p in threadpool_info()])


def encoded(x):
    return (json.dumps(x,default=to_json,allow_nan=False,ensure_ascii=False,
                       indent=None if type(x)==list else 2)+'\n').encode('utf8')


def save(path,obj):
    data = encoded(obj)
    with path.open('xb') as f:
        f.write(gzip.compress(data,compresslevel=6,mtime=0) if path.suffix=='.gz' else data)


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix=='.gz' else data)


def clean(x):
    if isinstance(x,dict):
        return {k:clean(v) for k,v in x.items() if k!='seconds'}
    if isinstance(x,list):
        return [clean(v) for v in x]
    return x


def settings():
    return [(3,m,mode) for m in RATES for mode in MODES]+[(4,m,'joint') for m in EXTRA]


def compute(folder):
    data = []
    for d,m,mode in settings():
        p = siblings(d,m)
        record = solve(p,mode,tol=GAP)
        item = dict(laterals=d,samples=m,solution=record)
        data.append(item)
        if record['status']!='gap':
            save(folder/'incomplete.json.gz',data)
            raise ArithmeticError(f'{d} {m} {mode} {record["status"]}')
        item['proof'] = checked(p,record,INNER if d==3 else None)
        if m==READINGS and d==3:
            item['reference'] = compare(p,mode)
    save(folder/'designs.json.gz',data)
    return data


def detailed_check(data):
    rows = []
    for item,(d,m,mode) in zip(data,settings(),strict=True):
        p = siblings(d,m)
        r,proof = item['solution'],item['proof']
        require((item['laterals'],item['samples'],r['mode'])==(d,m,mode),'Setting order')
        require(proof==checked(p,r,INNER if d==3 else None),'Independent verification')
        require(r['radius']==15 and r['status']=='gap' and proof['gap']<2.e-8,'Unverified optimum')
        tr = r['trace']
        require(all(x['round']==j+1 for j,x in enumerate(tr)) and
                all(a['upper']>=b['upper'] and a['lower']<=b['lower'] and a['rows']<b['rows']
                    for a,b in zip(tr,tr[1:])) and
                tr[-1]['lower']==r['lower'] and tr[-1]['upper']==r['upper'],'Bound record')
        plan = r['plan']
        x = np.asarray(plan['u'])@np.asarray(plan['u']).T
        np.testing.assert_allclose(plan['X'],x,atol=1.e-13)
        require(abs(np.max(plan['sums'])-r['upper'])<1.e-12,'Risk total')
        entry = dict(d=d,samples=m,mode=mode,groups=len(p.groups),pairs=len(p.pairs),
                     iterations=len(tr),cuts=tr[-1]['rows'],lower=proof['lower'],upper=proof['upper'],
                     gap=proof['gap'],seconds=r['seconds'],reference=None)
        if d==3:
            entry.update(share_A=x[0,0],correlation=x[0,1]/np.sqrt(x[0,0]*x[1,1]))
            if m==READINGS:
                ref = item['reference']
                last = ref['trace'][-1]
                error = max(abs(ref[k]-proof['upper']) for k in ['solver_value','estimate'])
                require(error<2.e-7 and last['violation']<2.e-7,'Filter SDP disagreement')
                entry['reference'] = dict(delta=error,status=last['status'],violation=last['violation'],
                                          passes=len(ref['trace']),warnings=ref['warnings'])
        rows.append(entry)
    return rows


def main_plans(data):
    return {r['solution']['mode']:r['solution']['plan'] for r in data
            if r['samples']==READINGS and r['laterals']==3}


def summarize(data, histories, playback):
    rows = detailed_check(data)
    table = []
    for r in rows:
        if r['d']==3 and r['samples']==READINGS:
            cells = [card['methods'][r['mode']] for card in playback['cards']]
            fail = [x['wrong']+x['undecided'] for x in cells]
            n = playback['trials_per_map']
            require(all(a+b['correct']==n for a,b in zip(fail,cells)),'AC counts')
            table.append(dict(**r,counts=fail,trials=n,ac_worst=max(fail)/n,
                              ac_average=sum(fail)/(len(fail)*n),undecided=sum(x['undecided'] for x in cells)))
    require(len(table)==4,'Missing primary comparison')
    require(all((r['upper']<.05 if r['mode']=='joint' else r['lower']>.05) for r in table),
            'Check the 5 percent comparisons')
    main = next(r for r in data if r['laterals']==3 and r['samples']==READINGS and
                r['solution']['mode']=='joint')['solution']
    prices = np.zeros(4)
    for code,price in main['certificate']:
        if code[0]=='risk':
            prices[code[1]] += price
    require(min(prices)>0 and abs(sum(prices)-1)<1.e-7,'Risk prices')
    errors = []
    for f in main['plan']['filters']:
        i,j = f['pair']
        a,b = f['margins']
        errors.append(abs((a-b)/2-np.log(prices[i]/prices[j])/(a+b)))
    require(max(errors)<.002,'Pair price consistency')
    return dict(rows=rows,table=table,largest_gap=max(r['gap'] for r in rows),
                prices=prices,largest_KKT_residual=max(errors),
                history=[dict(r=x['calibration_mohm'],cap=x['history']['cap'],slack=x['history']['slack'],
                              vertices=len(x['history']['corners']),voltage_margin=x['screen']['margin_pu'])
                         for x in histories])


def export(folder,summary,data,*,verify=False):
    def write(filename,rows):
        buf = StringIO(newline='')
        writer = csv.DictWriter(buf,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
        contents = buf.getvalue().encode('utf-8-sig')
        if verify:
            require((folder/filename).read_bytes()==contents,f'Wrong {filename}')
        else:
            with (folder/filename).open('xb') as f:
                f.write(contents)
    rows = []
    for x in summary['table']:
        base = {k:x[k] for k in ('mode','share_A','correlation','lower','upper','iterations','gap',
                                'trials','ac_worst','ac_average','undecided')}
        for label,count in zip(('flat','AB','AC','BC'),x['counts'],strict=True):
            base[label+'_failures'] = count
        rows.append(base)
    write('comparison.csv',rows)
    primary = [z['solution'] for z in data if z['samples']==READINGS and z['laterals']==3]
    write('bounds.csv',[dict(mode=z['mode'],**row) for z in primary for row in z['trace']])
    write('commands.csv',[dict(mode=z['mode'],pair=i+1,A_plus_kW=3*a,C_plus_kW=3*c,
                                A_minus_kW=-3*a,C_minus_kW=-3*c)
                          for z in primary for i,(a,c) in enumerate(zip(*z['plan']['u'],strict=True))])


def check(folder):
    env = read(folder/'environment.json')
    require(env['locked']==check_vendor() and env['hash_lf']==sources(),'Source snapshot mismatch')
    data = read(folder/'designs.json.gz')
    validation = read(folder/'validation.json.gz')
    summaries = check_histories(validation['histories'])
    ac = replay(main_plans(data))
    require(json.loads(encoded(dict(histories=summaries,ac=ac)))==validation,'History or AC mismatch')
    result = summarize(data,summaries,ac)
    require(json.loads(encoded(result))==read(folder/'summary.json'),'Wrong table or summary')
    export(folder,result,data,verify=True)
    return result


def study(folder):
    start = perf_counter()
    folder.mkdir(parents=True,exist_ok=False)
    try:
        env = software()
        save(folder/'environment.json',env)
        histories = check_histories()
        data = compute(folder)
        playback = replay(main_plans(data))
        save(folder/'validation.json.gz',dict(histories=histories,ac=playback))
        summary = summarize(data,histories,playback)
        save(folder/'summary.json',summary)
        export(folder,summary,data)
        require(env['hash_lf']==sources(),'Source changed during computation')
        save(folder/'time.json',dict(seconds=perf_counter()-start))
    except Exception:
        save(folder/'failure.json',dict(error=format_exc()))
        raise
    return summary


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    action = cli.add_mutually_exclusive_group()
    action.add_argument('--check',action='store_true')
    action.add_argument('--compare',type=Path)
    a = cli.parse_args()
    with threadpool_limits(limits=1):
        summary = check(a.folder) if a.check else study(a.folder)
    if a.compare:
        for name in ('designs.json.gz','summary.json','validation.json.gz'):
            require(clean(read(a.folder/name))==clean(read(a.compare/name)),f'Changed {name}')
        for name in ('comparison.csv','commands.csv','bounds.csv'):
            require((a.folder/name).read_bytes()==(a.compare/name).read_bytes(),f'Changed {name}')
        print('Reproduced three numerical files and all three CSV tables, excluding timing.')
    print('method       rounds   upper bound    worst AC     average AC')
    for r in summary['table']:
        print(f"{r['mode']:12} {r['iterations']:4}     {r['upper']:.5%}       "
              f"{r['ac_worst']:.2%}       {r['ac_average']:.3%}")
    print(len(summary['rows']),'verified designs. Maximum probability gap',summary['largest_gap'])


if __name__=='__main__':
    main()

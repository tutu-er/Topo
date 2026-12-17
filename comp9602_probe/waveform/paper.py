"""Generate the tables, scalar fields and vector figures in both documents."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from shutil import copyfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

from .model import READINGS, siblings, require
from .prices import diagnostics
from .study import RATES, check, encoded, read

ROOT = Path(__file__).resolve().parent
INK,SEA,RUST,MUTED,GRID = '#183552','#006F6A','#B34416','#596D83','#D0DDE4'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'mathtext.fontset':'dejavusans',
                     'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':MUTED,
                     'xtick.color':INK,'ytick.color':INK,'axes.spines.right':False,
                     'axes.spines.top':False,'axes.axisbelow':True,
                     'axes.linewidth':.6,'xtick.major.size':2.4,'ytick.major.size':2.4,
                     'pdf.fonttype':42,'lines.solid_capstyle':'round'})


def finish(fig,file):
    fig.savefig(file,metadata=dict(CreationDate=None,ModDate=None,Creator='COMP9602'))
    plt.close(fig)


def network(file):
    """Keep labels when permuting branches. Two distinct homes per lateral."""
    fig = plt.figure(figsize=(3.49,1.09))
    ax = fig.add_axes((0,0,1,1),xlim=(-.48,3.48),ylim=(0,1))
    ax.axis('off')
    for i,(name,order) in enumerate([('0','ABC'),('AB','ABC'),('AC','ACB'),('BC','BCA')]):
        ax.text(i,.935,name,ha='center',va='center',weight='bold',size=8.7)
        def line(xs,ys,color=INK,width=1.02):
            ax.plot(xs,ys,color=color,lw=width,zorder=2)
        line([i,i],[.816,.678])
        ax.plot(i,.816,'s',ms=3.5,color=INK)
        ax.plot(i,.678,'o',ms=2.65,color=INK)
        if i:
            line([i,i-.155],[.678,.505],RUST,3.)
        for j,letter in enumerate(order):
            x = i+(j-1)*.31
            start = (i-.155,.505) if i and j<2 else (i,.678)
            line([start[0],x],[start[1],.353])
            line([x-.079,x,x+.079],[.21,.353,.21],MUTED,.86)
            for sign,dx in enumerate([-.079,.079]):
                home = 2*'ABC'.index(letter)+sign
                marker,color,ms = ('^',SEA,5.1) if home in (0,4) else (
                                   ('s',INK,4.2) if home in (2,5) else ('o',MUTED,3.4))
                ax.plot(x+dx,.21,marker,ms=ms,color=color,mew=.8,
                        mfc=('white' if marker=='o' else color),zorder=3)
            ax.text(x,.061,letter,size=7.7,va='center',ha='center')
    finish(fig,file)


def margin(file,plane):
    """One-dimensional sufficient statistic for the 0 versus AB test."""
    d = plane['separation']
    left = plane['margins'][0]
    fig = plt.figure(figsize=(3.49,1.27))
    ax = fig.add_axes((.035,.195,.93,.788),xlim=(-2.9,d+2.9),ylim=(0,.49))
    ax.spines['left'].set_visible(False)
    ax.set_yticks([])
    x = np.linspace(-3,d+3,1200)
    for center,tint,name,shade in [(0,INK,'0',x>=left),(d,SEA,'AB',x<=left)]:
        y = np.exp(-.5*(x-center)**2)/np.sqrt(2*np.pi)
        ax.plot(x,y,color=tint,lw=1.45)
        ax.fill_between(x,0,y,where=shade,color=tint,alpha=.52)
        ax.text(center,.427,name,ha='center',weight='bold',color=tint)
    ax.plot([d/2]*2,[0,.205],ls=(0,(3,2)),lw=1.1,color=MUTED)
    ax.plot([left]*2,[0,.298],lw=1.5,color=RUST)
    ax.text(d/2-.065,.243,f'{d/2:.3f}',color=MUTED,ha='right',va='center')
    ax.text(left+.12,.335,f'{left:.3f}',color=RUST,ha='right',va='center',weight='bold')
    ax.set_xticks([0,d],['0',f'{d:.3f}'])
    finish(fig,file)


def convergence(file,sol):
    rows = sol['trace']
    a = np.array([r['round'] for r in rows])
    lo,hi = (np.array([r[k] for r in rows]) for k in ['lower','upper'])
    fig = plt.figure(figsize=(3.49,1.64))
    ax = fig.add_axes((.133,.257,.832,.69))
    ax.set(ylim=(-.003,.078),xlim=(.7,a[-1]+.2),xticks=[1,3,5,7,9,11,14],
           yticks=[0,.02,.04,.06],xlabel='LP round')
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    ax.grid(axis='y',color=GRID,lw=.6)
    ax.plot(a,hi,'o-',color=SEA,lw=1.5,ms=3.2,label='Feasible')
    ax.plot(a,lo,'s--',color=RUST,lw=1.1,ms=2.8,mfc='white',label='Dual')
    ax.legend(loc='upper right',frameon=False,ncol=2,fontsize=7.7,
              handlelength=1.75,borderaxespad=.28,columnspacing=.9,handletextpad=.48)
    ax.text(13.9,.017,'Final gap '+r'$<10^{-8}$',ha='right',color=INK)
    finish(fig,file)


def curves(file,rows):
    fig = plt.figure(figsize=(3.49,1.90))
    ax = fig.add_axes((.13,.218,.794,.57))
    ax.set(xlim=(1150,2460),xticks=RATES,ylim=(0,.148),yticks=[0,.05,.10,.14],
           xlabel='Readings per window')
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    ax.grid(axis='y',color=GRID,lw=.65)
    ax.axhline(.05,color=MUTED,ls=(0,(2,2)),lw=.84)
    for mode,color,mark,style,label in [('base',INK,'s','--','Baseline'),
                                         ('profiles',MUTED,'^',':','Profiles only'),
                                         ('thresholds',RUST,'D','-.','Thresholds only'),
                                         ('joint',SEA,'o','-','Joint')]:
        yy = [r['upper'] for r in rows if r['d']==3 and r['mode']==mode]
        ax.plot(RATES,yy,ms=3.72 if mode=='joint' else 3.28,marker=mark,ls=style,
                label=label,lw=1.85 if mode=='joint' else 1.26,color=color,
                mfc=color if mode=='joint' else 'white',mew=.9)
    ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.472,1.00),frameon=False,
              columnspacing=1.4,handlelength=2.46,handletextpad=.55,borderpad=.08,fontsize=7.8)
    finish(fig,file)


def controls(file,table):
    fig = plt.figure(figsize=(5.96,1.82))
    ax = fig.add_axes((.084,.165,.885,.741))
    for j in range(4):
        y = [row['counts'][j]/row['trials'] for row in (table[0],table[-1])]
        ax.plot([j-.138,j+.138],y,'-',color='#AABBC9',lw=1.65,zorder=1)
        for h,(value,style,tint,label) in enumerate(zip(y,['s','o'],[INK,SEA],['Baseline','Joint'])):
            xx = j+(-.138 if h==0 else .138)
            ax.plot(xx,value,style,ms=6.5,color=tint,label=label if j==0 else None)
            ax.text(xx,value+.0057,f'{100*value:.2f}%',va='bottom',ha='center',color=tint,size=9,
                    bbox=dict(fc='white',ec='none',pad=.45))
    ax.set(ylim=(-.001,.086),xlim=(-.47,3.47),xticks=range(4),yticks=[0,.02,.04,.06,.08])
    ax.set_xticklabels(['0','AB','AC','BC'],size=10)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    ax.grid(axis='y',color=GRID,lw=.68)
    ax.legend(loc='upper center',ncol=2,frameon=False,fontsize=9,handletextpad=.23)
    finish(fig,file)


def disk(file,plan,angle):
    """Show the necessary sign of the cross term, not a feasible risk region."""
    fig = plt.figure(figsize=(2.39,2.04))
    ax = fig.add_axes((.189,.139,.76,.849))
    ax.set_aspect('equal','box')
    ax.set(xlim=(-.055,1.06),ylim=(-.535,.545),
           xticks=[0,.5,1],yticks=[-.5,0,.5])
    t = np.linspace(0,np.pi,481)
    x = .5+.5*np.cos(t)
    z = .5*np.sin(t)
    stop = angle['max_cross'][1]
    ax.fill_between(x,np.maximum(-z,stop),z,color='#F8E3D7')
    ax.plot(x,z,color=INK,lw=1.)
    ax.plot(x,-z,color=INK,lw=1.)
    ax.axhline(0,color=MUTED,ls='--',lw=.72)
    ax.plot([.001,.999],[stop,stop],color=RUST,lw=1.12)
    ax.text(.5,.194,r'$\eta>5\%$',ha='center',va='center',color=RUST,size=11)
    a,b = plan['X'][0]
    ax.plot(a,b,'o',color=SEA,ms=5)
    ax.text(a+.061,b,r'$X^\star$',ha='left',va='center',color=SEA,size=10)
    ax.text(1.024,-.45,r'$x$',ha='center',va='center',size=9.5)
    ax.text(.019,.46,r'$z$',ha='center',va='center',size=9.5)
    finish(fig,file)


def figures(main,summary,priced):
    report,notes = [ROOT/s/'figures' for s in ('report','notes')]
    for path in (report,notes):
        path.mkdir(exist_ok=True)
    network(report/'network.pdf')
    margin(report/'margin.pdf',main['plan']['filters'][0])
    convergence(report/'convergence.pdf',main)
    curves(report/'curves.pdf',summary['rows'])
    for name in ('network','margin','convergence','curves'):
        copyfile(report/(name+'.pdf'),notes/(name+'.pdf'))
    controls(notes/'failures.pdf',summary['table'])
    disk(notes/'disk.pdf',main['plan'],priced['angle'])


def array2(a,n):
    return r'\begin{bmatrix}'+r'\\'.join(
        ' & '.join(f'{z:.{n}f}' for z in row) for row in a)+r'\end{bmatrix}'


def values(data,summary,priced,validation,zh=False):
    table = summary['table']
    names = ['正交＋中点','仅调功率方向','仅调阈值','联合优化'] if zh else [
             'Baseline','Profiles only','Thresholds only','Joint']
    solutions = {r['solution']['mode']:r['solution'] for r in data
                 if r['samples']==READINGS and r['laterals']==3}
    main = solutions['joint']
    plan = main['plan']
    base,b,th,j = table

    def risk(r):
        return f"{100*r:.3f}"

    def row(r,label):
        values = [label,f"{100*r['share_A']:.1f}",'$'+f"{r['correlation']:.3f}"+'$',
                  str(r['iterations']),risk(r['upper']),f"{100*r['ac_worst']:.2f}",risk(r['ac_average'])]
        if r['mode']=='joint':
            for k in [0,4,5]:
                values[k]=r'\textbf{'+values[k]+'}'
        if r['mode']=='profiles':
            values[-1]=r'\textbf{'+values[-1]+'}'
        return ' & '.join(values)+r'\\'

    a,rev = plan['filters'][0]['margins']
    extra = [r for r in summary['rows'] if r['d']==4]
    require(all(x['undecided']==0 for x in table),'Nonzero abstentions')
    require(len(data)==22 and summary['largest_gap']<1.1e-8,'Design validation')
    require(max(r['reference']['delta'] for r in table)<4.e-8,'SDP check')
    require(max(r['proof']['largest_old_difference'] for r in data
                if r['laterals']==3)<1.00001,'Inner witness')
    require(j['iterations']==len(main['trace'])==14,'LP passes')
    require(j['gap']<6.e-9 and j['cuts']==243,'Final bounds')
    require(min(r['slack'] for r in summary['history'])>4.39,'History margin')
    require(all(c['truth']['truth_in_set'] for c in validation['ac']['cards']),'AC domain')
    require(validation['ac']['trials_per_map']==5000,'Wrong denominator')
    require(all(r['seconds']>0 for r in table),'Missing time')
    q = priced['sequential']
    pair_names = ['0,AB','0,AC','0,BC','AB,AC','AB,BC','AC,BC']
    angle = priced['angle']
    a0,a1 = [Fraction(str(x)) for x in angle['intercept']]
    g0,g1 = [Fraction(str(x)) for x in angle['slope']]
    A,G = f'{float(a0):.6f}',f'{float(g1):.6f}'
    require(a1>=a0 and g1>=g0 and a0-Fraction(A)>=max(abs(x-Fraction(G)) for x in (g0,g1))/2,
            'Six-place supporting inequality')
    require(Fraction(A)-Fraction(18,1000)*Fraction(G)>Fraction(1,20),'Rounded angle cutoff')
    V = dict(AngleBase=A,AngleSlope=G,
        ResultRows='\n'+'\n'.join(row(r,name) for r,name in zip(table,names,strict=True))+'\n',
        CountRows='\n'+'\n'.join(name+' & '+' & '.join(map(str,r['counts']))+r'\\'
                           for r,name in zip(table,names,strict=True))+'\n',
        MarginRows='\n'+'\n'.join(label+' & '+' & '.join(f"{v:.3f}" for v in
                          [x['separation'],*x['margins'],*list(100*ndtr(-np.array(x['margins'])))])+r'\\'
                          for label,x in zip(pair_names,plan['filters'],strict=True))+'\n',
        OptX=array2(np.array(plan['X']),4),OptP=array2(3*np.array(plan['u']),3),
        KappaNum=f'{siblings().kappa:.3f}',BaseRisk=risk(base['upper']),JointRisk=risk(j['upper']),
        MidRisk=risk(b['upper']),ShiftRisk=risk(th['upper']),
        LowerVal=f"{j['lower']:.12f}",UpperVal=f"{j['upper']:.12f}",
        JointWorst=f"{100*j['ac_worst']:.2f}",BaseWorst=f"{100*base['ac_worst']:.2f}",
        BaseMean=risk(base['ac_average']),JointMean=risk(j['ac_average']),
        MinMean=risk(b['ac_average']),Rounds=j['iterations'],FinalRows=j['cuts'],
        GapMantissa=f"{j['gap']*1.e9:.3f}",FrozenRisk=risk(q['upper']),
        ExtraGain=risk(q['upper']-j['upper']),LowerFrozen=f"{q['lower']:.12f}",
        UpperFrozen=f"{q['upper']:.12f}",Share=f"{100*j['share_A']:.1f}",
        Cosine=f"{j['correlation']:.3f}",ActGap=f"{a+rev:.3f}",Midpoint=f"{(a+rev)/2:.3f}",
        FlatMargin=f"{a:.3f}",BackMargin=f"{rev:.3f}",FlatTail=risk(ndtr(-a)),BackTail=risk(ndtr(-rev)),
        MiddleTail=risk(ndtr(-(a+rev)/2)),WeightedE=f"{priced['equilibrium']['matrix'][0][0]:.5f}",
        Prices=', '.join(f"{p:.3f}" for p in summary['prices']),
        FrozenPrices=', '.join(f"{p:.4f}" for p in q['weights']),
        VLow=f"{min(x['screen']['min_pu'] for x in validation['histories']):.5f}",
        VHigh=f"{max(x['screen']['max_pu'] for x in validation['histories']):.5f}",
        CapA=f"{summary['history'][0]['cap']:.3f}",CapB=f"{summary['history'][1]['cap']:.3f}",
        SlackA=f"{summary['history'][0]['slack']:.3f}",SlackB=f"{summary['history'][1]['slack']:.3f}",
        LargeLo=risk(extra[0]['upper']),LargeHi=risk(extra[1]['upper']),
        LargeRounds=extra[0]['iterations'],LargeMore=extra[1]['iterations'],
        BestTerms=', '.join(risk(x) for x in plan['tails'][0][1:]),PairsDenom=j['trials'])
    for key,r in [('Base',base),('Joint',j)]:
        p = solutions[r['mode']]['plan']
        V[key+'Counts']=', '.join(map(str,r['counts']))
        V[key+'MapRisks']=', '.join(risk(x) for x in p['sums'])
        V[key+'Dist']=', '.join(f"{x['separation']:.3f}" for x in p['filters'][:3])
    return ''.join(r'\newcommand{'+'\\'+k+'}{'+str(v)+'}\n' for k,v in V.items())


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    a = cli.parse_args()
    with threadpool_limits(limits=1):
        summary = check(a.folder)
        env = read(a.folder/'environment.json')
        require((env['highs'],env['versions']['scipy'],env['versions']['clarabel'])==
                ('1.8.0','1.15.3','0.11.1'),'Report solver version mismatch')
        data = read(a.folder/'designs.json.gz')
        validation = read(a.folder/'validation.json.gz')
        priced = read(a.folder/'prices.json')
        require(encoded(diagnostics(data))==encoded(priced),'Prices not recomputed')
    row = next(r['solution'] for r in data if r['samples']==READINGS and r['laterals']==3
               and r['solution']['mode']=='joint')
    figures(row,summary,priced)
    for target in ['report','notes']:
        txt = values(data,summary,priced,validation,target=='notes')
        (ROOT/target/'generated.tex').write_text(txt,encoding='utf8',newline='\n')
    print('Generated the two documents from the verified designs, price checks and AC records.')


if __name__=='__main__':
    main()

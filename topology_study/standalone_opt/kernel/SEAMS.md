# What make_kernel.py fixed and seamed (generated)

Order of application in gen/engine.copied(), per module of the study at 8190842: read the file, LF line ends, rename `ptid.` to `kernel.`, then the FIXES (exact text after the rename, each found exactly its expected count of times), then the SEAMS (exact text within their scope, each found exactly its expected count of times; every replacement's offset is recorded for check 1's positional inverse). **The seams are applied before the fold**: the fold (FOLDS.md) then runs on the seamed text to a fixed point, and the trim keeps what opt/core.py reaches. Scopes: `module` (the file's text outside its top-level defs and classes), `func:<name>` (a top-level def), `method:<Class>.<name>`.

## FIXES

### F1: `cases/edp.py`, scope module (exact text), expected 1, found 1

the EDP profiles: standalone_opt/data/edp_profiles.npz; no environment variable

old:

```python
OUT = ROOT/"outputs"/"topology_study"/"edp_profiles.npz"
```

new:

```python
OUT = Path(__file__).resolve().parents[2]/"data"/"edp_profiles.npz"   # standalone_opt/data (setup_data.py)
```

### F2: `cases/paths.py`, scope module (exact text), expected 1, found 1

OUTPUTS: standalone_opt/results; no environment variable

old:

```python
STUDY = Path(__file__).resolve().parents[2]                       # topology_study/
OUTPUTS = Path(os.environ.get("PTID_OUTPUTS", STUDY.parent/"outputs"))
```

new:

```python
STUDY = Path(__file__).resolve().parents[2]                       # standalone_opt/
OUTPUTS = STUDY/"results"                                          # run files (not data)
```

### F3: `runs/main_cases.py`, scope module (exact text), expected 1, found 1

the PV profiles: standalone_opt/data/pvgis_oviedo_2019; no environment variable

old:

```python
PV_DIR = Path(__file__).resolve().parents[3]/"data_external"/"pvgis_oviedo_2019"
```

new:

```python
PV_DIR = Path(__file__).resolve().parents[2]/"data"/"pvgis_oviedo_2019"   # standalone_opt/data (setup_data.py)
```

### F4: `runs/main_cases.py`, scope module (exact text), expected 1, found 1

E15's real EDP feeders (ptid/runs/feeder_case.py, not copied): the main layouts only (as make_topo.py:55-59)

old:

```python
    if name.startswith("feeder_"):              # a real feeder's own customers (kernel.runs.feeder_case, E15)
        from kernel.runs.feeder_case import feeder_profiles
        return feeder_profiles(name)
```

new:

(empty: a pure deletion)

### F5: `runs/node_probe.py`, scope module (exact text), expected 1, found 1

the value of a resolved question: 20000 CNY, so PS.psi = 20000 / M at import, as main_cases.probe_settings builds it (main_cases.py:1742)

old:

```python
VALUE = 2000.                       # CNY per resolved question
```

new:

```python
VALUE = 20000.                      # CNY per resolved question
```

### F6: `runs/node_probe2.py`, scope module (exact text), expected 1, found 1

only the deleted module ST used SHORT

old:

```python
from kernel.runs.node_pipeline import SHORT
```

new:

(empty: a pure deletion)

### F7: `runs/node_probe2.py`, scope module (exact text), expected 1, found 1

only the deleted module ST used settings

old:

```python
from kernel.runs.node_roots_e2e import settings
```

new:

(empty: a pure deletion)

### F8: `runs/node_probe2.py`, scope module (exact text), expected 1, found 1

the day's budget (cap_hour, cap_day) = (2000, 30000) CNY, as day_replay's budget sets it through main_cases.probe_settings (day_replay.py:190, main_cases.py:1738-1742)

old:

```python
CAPS = {ARM: (150., 2000.)}
```

new:

```python
CAPS = {ARM: (2000., 30000.)}
```

### F9: `runs/node_probe2.py`, scope module (exact text), expected 1, found 1

the module's Algorithm 1 settings (SHORT's arm D): refit takes `st` as an argument (seam S4), so no module ST is left to read

old:

```python
ST = settings(SHORT)["D"]
```

new:

(empty: a pure deletion)

### F10: `runs/node_probe2.py`, scope module (exact text), expected 1, found 1

the leader's polish margin at a probing day's end: m, as main_cases.probe_settings sets it (main_cases.py:1756)

old:

```python
PREV_POLISH = 1e-3     # the end of a probing day
```

new:

```python
PREV_POLISH = M        # the end of a probing day
```

## SEAMS

### S1a: `method/model.py`, scope `module`, expected 1, found 1

the price's environment reads and their validation (model.py:35-44) deleted: the price is Model's `price` argument (S1b); a pure deletion

old:

```python
PENALTY = os.environ.get("PTID_PENALTY", "orig")   # the P2 study (2026-12-17; experiments/node_miqp/P2/PROTOCOL.md):
                              # the base line price beta (H units, per line) of every Model. "orig": p_s ln N / 2 - lam
                              # (the method: ln N - 1.96 with p_s = 2); "bic": p_s ln N / 2 (pure BIC, lam = 0); "p2":
                              # 1/2 ln[N (1 + (N - 1) eta_s)], eta_s = mu_2 / mu_1 of G_s = sum_i X_i'X_i, X_i = meter
                              # i's time-centred (P_i, Q_i) (pu). Read once per process; worker processes inherit the
                              # environment
ETA_HOURS = int(os.environ.get("PTID_ETA_HOURS", "0")) or None   # "p2": eta_s from the first ETA_HOURS hours only (the
                              # passive history of a probing day, held fixed while N grows); None: all the Model's hours
if PENALTY not in ("orig", "bic", "p2"):
    raise ValueError(f"PTID_PENALTY must be orig, bic or p2, not {PENALTY!r}")
```

new:

(empty: a pure deletion)

### S1b.1: `method/model.py`, scope `method:Model.__init__`, expected 1, found 1

Model takes the price (kind, eta_hours) as a required keyword; it binds the locals that lines 168-176 read, unchanged in text; the validation moved from model.py:43-44 (its message without the environment variable's name)

old:

```python
    def __init__(self, P, Q, Y, V0sq, u=None, lam=1.96, pq_sigma=.005, *, p_s=None):
```

new:

```python
    def __init__(self, P, Q, Y, V0sq, u=None, lam=1.96, pq_sigma=.005, *, p_s=None, price):
        PENALTY, ETA_HOURS = price
        if PENALTY not in ("orig", "bic", "p2"):
            raise ValueError(f"price kind must be orig, bic or p2, not {PENALTY!r}")
```

### S1b.2: `method/model.py`, scope `method:Model.__init__`, expected 1, found 1

the eta hours on the Model, for the price records (logging only)

old:

```python
        self.eta = None
```

new:

```python
        self.eta = None
        self.eta_hours = ETA_HOURS
```

### S2.1: `runs/node_study.py`, scope `func:model_of`, expected 1, found 1

price = (kind, eta_hours), passed by the driver to every Model of a job (section 7); no environment read

old:

```python
def model_of(data, lam=1.96, load=None):
```

new:

```python
def model_of(data, lam=1.96, load=None, *, price):
```

### S2.2: `runs/node_study.py`, scope `func:model_of`, expected 1, found 1

model_of's Model gets the price

old:

```python
u if load else None, lam), bool(load)
```

new:

```python
u if load else None, lam, price=price), bool(load)
```

### S3.1: `method/identify.py`, scope `func:identify`, expected 1, found 1

price = (kind, eta_hours), passed by the driver to every Model of a job (section 7); no environment read

old:

```python
def identify(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None):
```

new:

```python
def identify(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), log=None, *, paired_first=None, price):
```

### S3.2: `method/identify.py`, scope `func:identify`, expected 1, found 1

identify's first tree gets the price

old:

```python
first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say)
```

new:

```python
first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st, say, price=price)
```

### S3.3: `method/identify.py`, scope `func:first_tree`, expected 1, found 1

price = (kind, eta_hours), passed by the driver to every Model of a job (section 7); no environment read

old:

```python
def first_tree(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), say=lambda *_: None):
```

new:

```python
def first_tree(P, Q, Y, V0sq, Ppcc=None, Qpcc=None, st=Settings(), say=lambda *_: None, *, price):
```

### S3.4: `method/identify.py`, scope `func:first_tree`, expected 1, found 1

first_tree's Model gets the price

old:

```python
model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)
```

new:

```python
model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s, price=price)
```

### S4.1: `runs/node_probe2.py`, scope `func:refit`, expected 1, found 1

refit takes Algorithm 1's settings `st` (in place of the module ST, deleted by a FIX) and the price

old:

```python
def refit(data, seconds=SECONDS, prev=None, undecided=None, search=None):
```

new:

```python
def refit(data, seconds=SECONDS, prev=None, undecided=None, search=None, *, st, price):
```

### S4.2: `runs/node_probe2.py`, scope `func:refit`, expected 19, found 19

refit's settings are its argument st (14 in code, 5 in the docstring); seamed before the fold, so the fold folds refit's tests on the SETTINGS keys (end_prune, decided_step, prev_prune, prev_margin)

old:

```python
ST.
```

new:

```python
st.
```

### S4.3: `runs/node_probe2.py`, scope `func:refit`, expected 2, found 2

identify(..., ST) and end_margin(ST): without the second, a leftover ST would be written silently (mentions() records a bare name only when imported or bound) and raise NameError at refit's first call

old:

```python
ST)
```

new:

```python
st)
```

### S4.4: `runs/node_probe2.py`, scope `func:refit`, expected 1, found 1

the docstring's last ST token: refit has no `ST` left

old:

```python
(ST:
```

new:

```python
(st:
```

### S4.5: `runs/node_probe2.py`, scope `func:refit`, expected 1, found 1

refit's identify gets the price

old:

```python
data["Qpcc"], st)
```

new:

```python
data["Qpcc"], st, price=price)
```

### S4.6: `runs/node_probe2.py`, scope `func:refit`, expected 1, found 1

refit's model_of gets the price

old:

```python
model_of(data, load=out["gate"]["load"])
```

new:

```python
model_of(data, load=out["gate"]["load"], price=price)
```

### S5.1: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the probing day takes the price and the climbs (start_climb, switch_climb: the S8 switches, in place of the module globals START_CLIMB and SWITCH_CLIMB)

old:

```python
def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None):
```

new:

```python
def probe_day(f, sim, data, tree, first_hour, seconds=SECONDS, attached=(), world=None, *, price, start_climb,
              switch_climb):
```

### S5.2: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the day's start model gets the price

old:

```python
model_of(data)
```

new:

```python
model_of(data, price=price)
```

### S5.3: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the day's start model (load kept) gets the price

old:

```python
model_of(data, load=True)
```

new:

```python
model_of(data, load=True, price=price)
```

### S5.4: `runs/probe_cert.py`, scope `func:probe_day`, expected 2, found 2

every hour's model and the hour-24 model get the price

old:

```python
model_of(data, load=load)
```

new:

```python
model_of(data, load=load, price=price)
```

### S5.5: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the start's Climb: the argument start_climb

old:

```python
climb_it=START_CLIMB)
```

new:

```python
climb_it=start_climb)
```

### S5.6: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the Climb after a leader switch: the argument switch_climb

old:

```python
climb_it=SWITCH_CLIMB)
```

new:

```python
climb_it=switch_climb)
```

### S5m: `runs/probe_cert.py`, scope `module`, expected 1, found 1

the module globals START_CLIMB and SWITCH_CLIMB (probe_cert.py:819-823) deleted: probe_day's arguments (S5); a pure deletion

old:

```python
# Phase S, the intraday Climb ablation (2026-12-17, the user: "D1: retain the initial Climb, but directly rebuild
# Questions after each Leader switch. D3: remove both the initial and post-switch Climb. Directly construct Questions
# from the current Leader, without additional Polish or iterative climbing"). True / True is VAL0's day (D0).
START_CLIMB = True      # the day's first questions come from the climbed start tree (False: from the start tree)
SWITCH_CLIMB = True     # after a leader switch, the questions come from the climbed leader (False: from the leader)
```

new:

(empty: a pure deletion)

### S5b.1: `runs/probe_cert.py`, scope `module`, expected 1, found 1

a log of the hour-24 Model (outside `targets`)

old:

```python
CLIMBS = []     # phase S (log only, 2026-12-17): (passes, the last pass moved) of each climb of the current day
```

new:

```python
CLIMBS = []     # phase S (log only, 2026-12-17): (passes, the last pass moved) of each climb of the current day
DAY_MODEL = []      # opt (log only): the day's last Model (after hour 24), for its price record
```

### S5b.2: `runs/probe_cert.py`, scope `func:probe_day`, expected 1, found 1

the hour-24 Model stored for its price record (log only; nothing in targets changes)

old:

```python
    model, _ = model_of(data, load=load, price=price)
    H = {k: score(model, T) for k, T in trees.items()}
```

new:

```python
    model, _ = model_of(data, load=load, price=price)
    DAY_MODEL[:] = [model]
    H = {k: score(model, T) for k, T in trees.items()}
```

### S6.1: `runs/probe_cert.py`, scope `func:day_end`, expected 1, found 1

VAL0's day end takes Algorithm 1's settings and the price

old:

```python
def day_end(f, data, lead, seconds=SECONDS, undecided=None):
```

new:

```python
def day_end(f, data, lead, seconds=SECONDS, undecided=None, *, st, price):
```

### S6.2: `runs/probe_cert.py`, scope `func:day_end`, expected 1, found 1

the End Climb's model gets the price

old:

```python
model_of(data)
```

new:

```python
model_of(data, price=price)
```

### S6.3: `runs/probe_cert.py`, scope `func:day_end`, expected 1, found 1

the End Climb's model (load kept) gets the price

old:

```python
model_of(data, load=True)
```

new:

```python
model_of(data, load=True, price=price)
```

### S6.4: `runs/probe_cert.py`, scope `func:day_end`, expected 1, found 1

the day end's refit gets st and the price

old:

```python
node_probe2.refit(data, seconds, prev=lead, undecided=undecided)
```

new:

```python
node_probe2.refit(data, seconds, prev=lead, undecided=undecided, st=st, price=price)
```

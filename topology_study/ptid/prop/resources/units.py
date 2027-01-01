"""The per-unit base, the random key and the powers' conversions that every part shares."""
BASE_KV, BASE_MVA = .4, .2
BASE_KW = BASE_MVA*1000.        # an hourly order of 1 pu is 200 kWh
SEED = 20261128                 # every random stream of the cases starts from it
QUARTER = .25                   # h: the loads, the devices and the power flow run in quarter-hours, the meters by the hour

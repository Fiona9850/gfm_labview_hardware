# Closed-loop simulation, 23 Dec (offline, not tested on hardware)
Plant: Lf 4 mH, Rf 0.2513, Cf 6.6 uF (star), averaged inverter, Vdc 700. Grid is greyed out in the OPAL photo, so an RL load is used.
Load sized from LabVIEW readings (P 7.9 kW, Q 1.4 kvar, 335 V). The load block's R-L connection is NOT known: both series and parallel tested.
Loop 300 us; AI-to-AO delay swept from 0.33 to 1.67 loops (1 loop = main case). Growth rate in 1/s, positive = unstable.

| Step 8 / Step 6 set at 300 us, delay 1 loop, PI on | series RL | parallel RL |
|---|---|---|
| design gains (Kp 12.566, Kp_v 0.08589) | +648 | +1.4 |
| Step 8 Kp 4.189, Ki*Ts 0.078957 | +494 | +4.5 |
| Step 8 and Step 6 both divided by 3 | +632 | +8.4 |

Design gains with a series load: stable at 100 us with a 1-loop delay (-63), unstable from 150 us upward.
A small positive number (1.4) is a very slow drift; time simulations with limits stayed bounded.

Candidate found by search (a structure change): remove the +vd/+vq feedforward in Step 8 and the +iOd/+iOq
feedforward in Step 6; Kp_c 2, Ki_c*Ts 0.36, Kp_v 0, Ki_v*Ts 0.013888. Worst growth -13 over both loads and delays 0.67 to 1.67 loops.
Time simulation with droop, limits and 5% missed loops stayed bounded, but slow. PI must be ON for this set.
Also: Vd_ref is about 354 V but Vdc/2 is 350 V, so m clips slightly at full load.

## First real closed-loop run, 23 Dec about 10:16 UTC (OPAL on 1, design gains, 300 us)
Unstable, as the series-load simulation predicted. iLd/iLq swing about +-100 A (rated peak 19.67 A), m_abc reaches about +-5 (limit +-1),
AO_volts hits 0 and 5 V all the time. PI_ON was off when last seen; the switch was hidden behind a chart during this run.

## Candidate set when the loop is slower than 300 us (candidate_slow_loop.py, offline only)
Candidate with Ki*Ts left at 0.36 / 0.013888: stable at 300, 315, 330, 360 and 400 us, both loads, delay 0.33 to 1.67 loops.
Worst growth -10.7 at 330 us, -8.1 at 400 us. Rescaling Ki*Ts barely changes it, so keep the 300 us values.
With PI_ON off the candidate is also stable (worst -5.7) but gives almost no voltage. Linear result; start-up not simulated.
Suggested start order: fresh run with PI_ON off, OPAL to 1, then PI_ON on straight away (PI_ON on while OPAL is 0 winds up the integrators).

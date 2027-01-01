"""The main result in simulation: 30 us FPGA controller (fixed point), OPAL plant at 100 us, OPAL outputs 60 us late.
Current-loop Kp 12.566 (500 Hz design value) against 6.283 (the value used in GFM_FPGA_Kp.vi). PI_ON switched on at 0.1 s."""
from loop_delay import run,st
for kp in(12.566,6.283):
    for pi_at,name in((9.,"PI_ON off"),(.1,"PI_ON on ")):
        H,g=run(t_out=6e-5,pi_at=pi_at,tend=.5,kw=dict(kpc=kp)); print(f"Kp {kp:6.3f}  {name}  {st(H)}",flush=True)

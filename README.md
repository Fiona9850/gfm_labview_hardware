# Grid-Forming (GFM) Inverter Controller in LabVIEW FPGA: Hardware

**Type: hardware** (controller hardware-in-the-loop). The controller runs on the FPGA of a real NI myRIO-1900. The inverter, filter and load run in real time on an OPAL-RT simulator. The two are connected by analog wires. Part of an M.Tech project on unified droop control of grid-forming inverters.

## Summary

A complete GFM controller (droop, voltage loop, current loop) was built in LabVIEW, first on the real-time processor of the myRIO and then on its FPGA. The processor version was too slow for a stable closed loop. The FPGA version runs every 30 µs and holds the voltage of a 10 kVA inverter that supplies 7.9 kW: 338 V against a 339 V reference.

![Stable closed loop](docs/images/closed_loop_stable.jpg)

*Closed loop on the FPGA, all control loops on. Top: line voltages, inductor currents, output currents. Bottom: Vd and Vq, P and Q, modulation signals.*

## 1. Objective

- Turn a GFM control design into a controller that runs on real hardware.
- Close the loop with a real-time inverter model through analog inputs and outputs.
- Find what loop time and gains give a stable closed loop.

## 2. Hardware setup

```mermaid
flowchart LR
  subgraph OPAL[OPAL-RT, 100 µs step]
    P[Average inverter + LC filter + load]
  end
  subgraph RIO[NI myRIO-1900 FPGA, 30 µs loop]
    C[GFM controller]
  end
  P -- "3 voltages, 6 currents, Vdc (0 to 4 V)" --> C
  C -- "ma, mb, mc (0 to 5 V)" --> P
  C -- "values for charts" --> PC[LabVIEW on the PC]
```

| Item | Value |
|---|---|
| Controller | NI myRIO-1900 (Zynq-7010), LabVIEW 2015 SP1 with the FPGA Module |
| Plant | OPAL-RT, average inverter, islanded (no grid) |
| Rating | 10 kVA, 415 V, 50 Hz, Vdc 800 V |
| Filter | Lf 4 mH, 0.2513 Ω; Cf 2.2 µF in delta (6.6 µF star) |
| Load | 9 kW, 2 kvar at rated voltage |

### Wiring

| Signal | myRIO pin | | Signal | myRIO pin |
|---|---|---|---|---|
| vab | A/AI0 | | iLb | C/AI0 |
| vbc | A/AI1 | | iLc | C/AI1 |
| vca | A/AI2 | | Vdc | B/AI3 |
| iOa | A/AI3 | | **ma (out)** | A/AO0, pin 2 |
| iOb | B/AI0 | | **mb (out)** | A/AO1, pin 4 |
| iOc | B/AI1 | | **mc (out)** | B/AO0, pin 2 |
| iLa | B/AI2 | | | |

Scaling: voltage = (x − 2)·586.9 V, current = (x − 2)·19.674 A, output = 2.5·m + 2.5 V, limited to 0 to 5 V.

## 3. Controller

| Step | Function | Equation or value |
|---|---|---|
| 1 | Scale the inputs | see above |
| 2 | Line to phase voltages, Clarke transform | abc to αβ |
| 3 | Park transform | d = α sinθ − β cosθ, q = α cosθ + β sinθ |
| 4 | P and Q with 30 Hz low-pass filter | P = 1.5(vα iα + vβ iβ), Q = 1.5(vβ iα − vα iβ) |
| 5a | P–ω droop and angle | ω = 314.159 − 1.2566·(P − P\*), θ = ∫ω dt (0.2 Hz/pu) |
| 5b | Q–V droop | Vd\* = 338.85 − 16.942·(Q − Q\*) (5 %/pu) |
| 6 | Voltage PI with output-current feed-forward | Kp 0.08589, Ki 46.293, ω·Cf 0.0020735 |
| 7 | Current limit, q-axis first | 23.61 A peak |
| 8 | Current PI with voltage feed-forward | Kp 6.2832, Ki 789.57, ω·Lf 1.2566 |
| 9, 10 | Inverse Park and inverse Clarke | dq to abc |
| 11 | Modulation and analog output | m = v/400 |

P and Q are in per unit of 10 kVA. P\* = Q\* = 0 in the tests.

**Gains.** The voltage loop was designed for a 45° phase margin. The current loop was designed for 500 Hz, which gives Kp = 12.566. The tests showed that this is too high with the delay of the real setup, so **Kp was halved to 6.283** (section 5).

## 4. FPGA implementation

- Fixed point, main type `<±,25,12>`, 40 MHz clock.
- Eight single-cycle timed loops hold the scaling, transforms, filter, both PI controllers and the output. The first design did not fit: outside these loops LabVIEW handles arrays one element at a time, which needed 20 627 LUTs, and the chip has 17 600.

| Resource | Used | Available | |
|---|---|---|---|
| LUT | 14 219 | 17 600 | 80.8 % |
| Slices | 4 334 | 4 400 | 98.5 % |
| DSP48 | 72 | 80 | 90 % |
| Loop time | 1 094 ticks (27.4 µs) needed | 1 200 ticks (30 µs) set | |

Values for `GFM_FPGA.vi`. `GFM_FPGA_Kp.vi` uses 98.4 % of the slices.

The loop time and the four constants that depend on it are front panel controls:

| Control | 30 µs (used) | 100 µs |
|---|---|---|
| Loop ticks | 1200 | 4000 |
| k filter | 0.00565487 | 0.0188496 |
| Ts over pi | 9.5493E-6 | 3.18312E-5 |
| Ki_v Ts | 0.00138879 | 0.00462931 |
| Ki_c Ts | 0.0236870 | 0.0789566 |

## 5. Results

### Real-time processor version

| Version | Real loop time | Closed loop |
|---|---|---|
| With charts | about 331 µs | unstable |
| Without charts, set to 300 µs | 300 µs | unstable |
| Without charts, set to 100 µs | 201 µs | too slow for the design |

A simulation of the loop needs 100 µs or less with the design gains. This is why the controller was moved to the FPGA.

### FPGA version, 30 µs loop

| Test | Result |
|---|---|
| Kp 12.566 | **Unstable**, shaking at about 1.3 kHz |
| Kp 6.283, PI integrators off | Stable: Vd 325 V, Vq −30 V, m 0.85 |
| Kp 6.283, PI integrators on | **Stable: Vd 338 V (reference 339 V), Vq 0 V, P 7.9 kW, Q 1.4 kvar, f 49.84 Hz, m 0.87** |

| Kp 12.566: unstable | Kp 6.283: stable |
|---|---|
| ![Unstable](docs/images/closed_loop_unstable_kp_12_57.jpg) | ![Stable](docs/images/closed_loop_stable.jpg) |

The frequency agrees with the droop: 50 − 0.2·0.79 = 49.84 Hz.

### Checks against calculation

| Check | Largest difference |
|---|---|
| Equations read from the 100 µs VI file against the design | 1.8E-4 |
| Fixed-point FPGA model against the 100 µs controller | 0.23 % of rated |
| Closed-loop model, OPAL-RT outputs 60 µs late | Same result as the lab: 12.566 unstable, 6.283 stable |

## 6. Discussion

- **Delay decides stability.** The analog path, the OPAL-RT step and the controller loop add up. A faster controller and a lower current-loop gain both reduce the effect.
- **Moving to the FPGA cut the loop time from 300 µs to 30 µs.**
- A 50 Hz ripple on Vd and Vq came and went every 20 to 40 s. It pointed to a loose contact on the mb wire, which puts a DC offset on one phase.

## 7. How to run

Needs LabVIEW 2015 SP1 with the Real-Time, FPGA and myRIO modules, a myRIO-1900 and an OPAL-RT model with the scaling in section 2.

1. Put this repository at `C:\GFM_CHIL`, so that the project is `C:\GFM_CHIL\labview\GFM_CHIL.lvproj`, and open the project.
2. Open `GFM_FPGA_Charts.vi`. In its *Open FPGA VI Reference* block, select the bitfile `GFMCHIL_FPGATarget_GFMFPGAKp_k2S-9bm0wJs.lvbitx` from `labview/FPGA Bitfiles` again. The saved path belongs to the original PC. No compile is needed.
3. Set the five 30 µs values from section 4.
4. Run `GFM_FPGA_Charts.vi` with **PI_ON off** and the modulation input of OPAL-RT switched off. Check the nine inputs and that *Real ticks* shows 1200.
5. Switch the OPAL-RT input to the myRIO signals. The loop is now closed.
6. Switch **PI_ON on**.

**To stop:** switch PI_ON off first, then OPAL-RT. Otherwise the integrators wind up. If that happens, stop and run the VI again, which resets the FPGA.

`Wire_Test_3_Sines.vi` sends three sines of different size (0.8, 0.5, 0.3) to check the output wires before the loop is closed.

## 8. Files

| Path | Content |
|---|---|
| `labview/GFM_CHIL.lvproj` | LabVIEW project |
| `labview/GFM_FPGA_Charts.vi` | Run this one: starts the FPGA and shows the waveforms |
| `labview/GFM_FPGA_Kp.vi` | Final FPGA controller, Kp 6.283 |
| `labview/GFM_FPGA.vi` | FPGA controller with the design gain, Kp 12.566 |
| `labview/FPGA Bitfiles/` | Compiled bitfiles of both |
| `labview/Wire_Test_3_Sines.vi` | Output wire test |
| `labview/realtime_version/` | Controller on the real-time processor (100 µs and 300 µs) |
| `labview/older_versions/` | Earlier stages of the controller |
| `analysis/fpga_model/` | Python model of the fixed-point controller and the closed loop |
| `analysis/realtime_loop_sim/` | Python study of loop time and delay |
| `analysis/vi_reader/` | Reads the equations out of a VI file and checks them |
| `docs/images/` | Screenshots |

The Python scripts need numpy. Example: `python analysis/fpga_model/closed_loop_check.py`.

## 9. Block diagrams

These are screenshots from development. Some constants in them are older than the values in section 3, such as the 16.69 A limit, the 0.5 Hz/pu droop and m = v/350.

| | |
|---|---|
| ![Inputs](docs/images/step1_inputs.jpg) Step 1: inputs | ![Filter and droop](docs/images/step4_step5_filter_droop.jpg) Steps 4 and 5: filter and droop |
| ![Angle and limit](docs/images/step5_step7_theta_limit.jpg) Steps 5 and 7: angle and current limit | ![Voltage PI](docs/images/step6_voltage_pi.jpg) Step 6: voltage PI |
| ![Current PI](docs/images/step8_current_pi.jpg) Step 8: current PI | ![Outputs](docs/images/step9_to_11_outputs.jpg) Steps 9 to 11: outputs |
| ![Charts VI](docs/images/charts_vi_block_diagram.jpg) Charts VI | ![Open loop](docs/images/open_loop_inputs.jpg) Inputs with the loop open |

## 10. Limitations

- Islanded operation with one load was tested. There was no grid connection and no power stage.
- The FPGA is nearly full. Anything added needs space freed first.
- OPAL-RT and the FPGA use separate clocks and are not synchronised.
- The project file was edited for this repository so that its paths fit `C:\GFM_CHIL`. If LabVIEW asks for a VI, select it in the `labview` folder.

## Related projects

| Project | Type |
|---|---|
| [gfl_inverter_simulation](https://github.com/Fiona9850/gfl_inverter_simulation) | Simulation: grid-following (GFL) inverter |
| [gfm_inverter_simulation](https://github.com/Fiona9850/gfm_inverter_simulation) | Simulation: grid-forming (GFM) inverter with droop |
| [unified_droop_simulation](https://github.com/Fiona9850/unified_droop_simulation) | Simulation: GFM inverter with unified droop |
| [gfm_labview_hardware](https://github.com/Fiona9850/gfm_labview_hardware) | Hardware: GFM controller on an NI myRIO FPGA, tested with OPAL-RT |

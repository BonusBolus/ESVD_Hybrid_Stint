from scipy.integrate import quad
from scipy.optimize import brentq
import numpy as np
import matplotlib.pyplot as plt

##########################################################################
###                      SET PARAMETERS                                ###
###                                                                    ###
##########################################################################

### ----------- Constants ----------- ###

g = 9.81 #gravitational constant
c_d = 0.9 #drag coefficient
rho = 1.2 #density of air
c_rr = 0.015 #rolling resistance coefficient (assumed, check tyres)

### ----------- Stint design variables ----------- ###

weight_empty = 300 #kg
weight_full = 660 #kg
wheel_d = 0.4 #m
A_stint = 1.77 #m^2 - official stint frontal area

### ----------- Stint Requirements ----------- ###

max_v_req = 5.56 #m/s
target_t = 5 #time to reach max speed (acceleration req) #s
max_range_req = 25e3 #m
max_hybrid_range_req = 50e3 #m
max_incline_req = 10 #%
max_incline_speed_req = 1.39 #m/s

##########################################################################
###                   OPTIMIZE PARAMETERS                              ###
##########################################################################

### ----------- Motor Selection ----------- ###

P_rated = 5e3 # Max power motor can deliver - W
T_rated = 300 #Max torque motor can deliver - Nm
n_max = 6000 # Motor speed limit [rpm], slide 24 example. Replace with the selected motor's limit.

### ----------- Drivetrain ----------- ###

i_gear = 1 # motor speed / wheel speed (reciprocal of the ratio in slides 19-24)

### ----------- Battery Selection ----------- ###

battery_type = "LiFePO4"  # Battery chemistry
V_system = 80            # Nominal system voltage [V]
V_cell = 3.2             # Nominal cell voltage [V]
e_spec = 100             # Specific energy [Wh/kg]
p_spec = 200             # Specific power [W/kg]

eta_drive = 0.85         # Total drivetrain efficiency [-]
DoD = 0.60               # Depth of discharge (20-80% SoC) [-]
P_aux = 100              # Auxiliary power consumption [W]

##########################################################################
###                   STANDARD PARAMETERS CALCULATIONS                           ###
##########################################################################

# Motor
w_base = P_rated / T_rated # Base speed is the motor speed at which the back-EMF has risen to the maximum voltage the supply (battery or inverter) can deliver while the motor runs at full flux. I
v_rm = (w_base * wheel_d / 2) / i_gear # v_rm is the vehicle speed at which the motor reaches its rated (base) speed.

# Speed
max_a_req = max_v_req / target_t # acceleration needed to reach top speed in time

##########################################################################
###                   CALCULATIONS                                     ###
##########################################################################

### ----------- Drag at certain v ----------- ###
def F_RL(v, m, A):
    return m * g * c_rr + 0.5 * rho * c_d * A * v**2

### ----------- Power --> Time ----------- ###
# Given power, how long does the acceleration take
def calc_t_f(P_m, v_max, m, v_rm, A):
    # The acceleration in electric car has two regions,
    # 0 - v_rm: the region from 0 to the rated motor vehicle speed; max torque, limited power
    #v_rm - v_max: the region from rated motor speed to max speed: limited torque, max power

    #if v_max is lower then the max rated speed, only integrate to that speed
    #(separate variable: v_rm itself must stay unchanged, it sets the traction force P_m / v_rm)
    v_end_1 = min(v_rm, v_max)

    #constant torque region
    #Integral in 0 - v_end_1 region. dv
    t, _ = quad(lambda v: 1 / (P_m / v_rm - F_RL(v, m, A)), 0, v_end_1)

    # constant-power region: v_rm -> v_max (only if v_max lies above base speed)
    if v_max > v_rm:
        t_2, _ = quad(lambda v: 1 / (P_m / v - F_RL(v, m, A)), v_rm, v_max)
        t += t_2

    return m*t

### ----------- Min power to reach top speed----------- ###
def calc_required_power_for_vmax(m, A, v_max, v_rm):
    #Calculate minum power to even be able to reach v_max. F_traction must be bigger than F_RL
    F_drag = F_RL(v_max, m, A)
    #traction is the power divided by the max speed (either vmax or v_rm depending on which is bigger)
    top_speed = max(v_max, v_rm)
    P_min = F_drag * top_speed #if power is bigger than this, it can reach top speed.
    
    return P_min
    
### ----------- Time --> Power ----------- ###
# Slove the problem where the time needed to accelerate to target speed tf(P) equals t_target: tf(P) - t_target = 0
def calc_power_for_acceleration(v_max, t_target, m, v_rm, A):
    
    P_min = calc_required_power_for_vmax(m, A, v_max, v_rm)
    #make it a bit bigger, so it can actually reach top speed
    P_min *= 1.0001
    #brentq finds root where  tf(P) - t_target = 0 
    #Find where tf(P) - t_target = 0 is true, from smallest possible power, to very high power
    return brentq(lambda P: calc_t_f(P, v_max, m, v_rm, A) - t_target, P_min, 1e7)


### ----------- Determine i for gradability ----------- ###
def calc_gear_ratio_for_gradability(grade_pct, v_incline, m, A, wheel_d, T_m, w_base_m):
    #grade in percent = a max
    sin_th = grade_pct / np.sqrt(100**2 + grade_pct**2)
    F_grade = m * g * sin_th
    
    #Total traction force needed 
    F_TR = F_grade + F_RL(v_incline, m, A)
    
    #Required wheel torque and minimum gear ratio
    r_wheel = wheel_d / 2
    T_TR = F_TR * r_wheel
    i_min = T_TR / T_m
    
    #Checks wheteher v_incline is still in the correct region
    v_rm_at_i = (w_base_m * r_wheel) / i_min
    in_const_torque = v_incline <= v_rm_at_i
    
    # If v_incline exceeds v_rm_at_i, motor is in the correct region,
    # which does not depend on gear ratio i but the motor power P_m must be >= F_TR * v_incline
    P_incline_req = F_TR * v_incline
    i_req = i_min
    
    return {
        "F_grade": F_grade,
        "F_TR": F_TR,
        "T_TR": T_TR,
        "i_min_torque": i_min,
        "P_incline_req": P_incline_req,
        "i_req": i_req,
        "v_rm_at_i": v_rm_at_i,
        "in_const_torque": in_const_torque
        }
    
### ----------- Explore Vmax (slides 21-24) ----------- ###

def explore_vmax(P_m=P_rated, T_m=T_rated, i=i_gear, n_max=n_max,
                 v_max=max_v_req, m=weight_full, A=A_stint, wheel_d=wheel_d):
    """Evaluate steady level-road speed with the model's ideal torque/power curve.

    v_max is the target [m/s]. v_top is limited by road load or motor RPM.
    i_star puts the motor at its RPM limit at the target, subject to available power.
    """
    if min(P_m, T_m, i, n_max, v_max, m, wheel_d) <= 0 or A < 0:
        raise ValueError("Motor ratings, ratio, speed, mass and wheel diameter must be positive, area nonnegative")

    r = wheel_d / 2
    w_max = n_max * 2 * np.pi / 60
    w_motor = v_max * i / r
    v_rm = (P_m / T_m) * r / i
    v_rpm = w_max * r / i
    i_star = w_max * r / v_max

    F_req = F_RL(v_max, m, A)
    P_req = F_req * v_max
    T_req = F_req * r / i
    T_available = min(T_m, P_m / w_motor) if i <= i_star else 0.0

    # Even without air drag, rolling resistance bounds the speed by P_m / F_roll.
    F_roll = F_RL(0, m, A)
    if T_m * i / r <= F_roll:
        v_load = 0.0
    else:
        v_load = brentq(lambda v: P_m / max(v, v_rm) - F_RL(v, m, A),
                        0, P_m / F_roll + 1)

    # Check the same gear against the climb and acceleration requirements.
    grade = calc_gear_ratio_for_gradability(max_incline_req, max_incline_speed_req,
                                           m, A, wheel_d, T_m, P_m / T_m)
    grade_ok = (i >= grade["i_req"] and P_m >= grade["P_incline_req"]
                and max_incline_speed_req <= v_rpm)
    # At force equilibrium the target is approached asymptotically.
    can_accelerate = i <= i_star and T_m > T_req and P_m > P_req
    t_req = calc_t_f(P_m, v_max, m, v_rm, A) if can_accelerate else np.inf

    return {
        "v_target": v_max, "n_max": n_max, "P_m": P_m, "m": m, "A": A,
        "i": i, "i_star": i_star, "v_rm": v_rm, "v_rpm": v_rpm,
        "v_load": v_load, "v_top": min(v_load, v_rpm),
        "F_req": F_req, "P_req": P_req, "T_req": T_req,
        "w_motor": w_motor, "n_motor": w_motor * 60 / (2 * np.pi),
        "T_available": T_available, "P_available": T_available * w_motor,
        "meets_vmax": i <= i_star and T_m >= T_req and P_m >= P_req,
        "acceleration_ok": t_req <= target_t,
        "grade_ok": grade_ok, "a_0": (T_m * i / r - F_roll) / m, "t_req": t_req,
    }

### ----------- Battery Calculations ----------- ###

def battery_cruise_power(v_cruise, m, A, eta_drive, P_aux):
    # electrical power drawn while cruising at constant v_cruise [W]
    F_cruise = F_RL(v_cruise, m, A)
    P_mech = F_cruise * v_cruise
    P_elec = P_mech / eta_drive + P_aux

    return P_elec

def battery_energy_required(P_elec, range_m, v_cruise, DoD):
    # nominal battery energy to drive range_m at v_cruise [Wh]
    t_drive = range_m / v_cruise / 3600
    E_usable = P_elec * t_drive
    E_nominal = E_usable / DoD

    return E_nominal

### ----------- Battery Mass (Energy) ----------- ###

def battery_mass_energy(E_nominal, e_spec):
    m_energy = E_nominal / e_spec

    return m_energy

### ----------- Required Battery Power ----------- ###

def battery_power_required(P_m, eta_drive, P_aux):
    P_bat = P_m / eta_drive + P_aux

    return P_bat

### ----------- Battery Mass (Power) ----------- ###

def battery_mass_power(P_bat, p_spec):
    m_power = P_bat / p_spec

    return m_power
### ----------- Battery Mass Selection ----------- ###

def battery_mass(m_energy, m_power):
    return max(m_energy, m_power)

### ----------- Selected Battery Capacity ----------- ###

def battery_capacity(m_bat, e_spec):
    return m_bat * e_spec

### ----------- Number of Cells in Series ----------- ###

def battery_cells_series(V_system, V_cell):
    return int(np.ceil(V_system / V_cell))

##########################################################################
###                   Results                                          ###
##########################################################################

### ----------- Results table ----------- ###
def print_results(P_m, v_max, t_target, m, v_rm, A, *, t_with_motor=None):
    P_min = calc_required_power_for_vmax(m, A, v_max, v_rm)
    P_req = calc_power_for_acceleration(v_max, t_target, m, v_rm, A)
    if t_with_motor is None:
        t_with_motor = calc_t_f(P_m, v_max, m, v_rm, A)
    ok = t_with_motor <= t_target

    rows = [
        ("Motor",        "Rated power",             f"{P_m/1e3:.2f}",     "kW"),
        ("",             "Rated torque",            f"{T_rated:.0f}",     "Nm"),
        ("",             "Gear ratio",              f"{i_gear}",          "-"),
        ("",             "Base speed (vehicle)",    f"{v_rm:.2f}",        "m/s"),
        ("Requirement",  "Top speed",               f"{v_max:.2f}",       "m/s"),
        ("",             "Time to top speed",       f"{t_target:.2f}",    "s"),
        ("Result",       "Regions used",            "torque only" if v_rm >= v_max else "torque + power", ""),
        ("",             "Min power to reach v_max",f"{P_min/1e3:.2f}",   "kW"),
        ("",             "Power needed for target", f"{P_req/1e3:.2f}",   "kW"),
        ("",             "Time with this motor",    f"{t_with_motor:.2f}","s"),
        ("",             "Meets requirement",       "YES" if ok else "NO", ""),
    ]

    line = "+" + "-" * 13 + "+" + "-" * 26 + "+" + "-" * 16 + "+" + "-" * 6 + "+"
    print(line)
    print(f"| {'Group':<11} | {'Quantity':<24} | {'Value':>14} | {'Unit':<4} |")
    print(line.replace("-", "="))
    for group, name, value, unit in rows:
        if group and group != "Motor":  # separator line before each new group (not before the first)
            print(line)
        print(f"| {group:<11} | {name:<24} | {value:>14} | {unit:<4} |")
    print(line)

    assert abs(calc_t_f(P_req, v_max, m, v_rm, A) - t_target) < 1e-6
    
    
### ----------- Results Table Determine i for gradability ----------- ###
def print_gradability_results(grade_pct, v_incline, m, A, T_m, P_m, w_base_m, wheel_d):
    res = calc_gear_ratio_for_gradability(grade_pct, v_incline, m, A, wheel_d, T_m, w_base_m)
    r_wheel = wheel_d / 2.0

    # Validate initial acceleration a_0 (slide 20 style) using full motor torque * i_req at v = 0
    F_trac_0 = (T_m * res["i_req"]) / r_wheel
    a_0 = (F_trac_0 - F_RL(0.0, m, A)) / m

    # Validate required power at steady incline speed v_incline
    power_ok = res["P_incline_req"] <= P_m

    rows = [
        ("Incline",    "Target grade",            f"{grade_pct:.2f}",              "%"),
        ("",           "Target incline speed",    f"{v_incline:.2f}",             "m/s"),
        ("",           "Gravity force F_grade",   f"{res['F_grade']:.1f}",        "N"),
        ("",           "Total force F_TR",        f"{res['F_TR']:.1f}",           "N"),
        ("",           "Required torque T_TR",    f"{res['T_TR']:.1f}",           "Nm"),
        ("Gear Ratio", "Min i (torque limit)",    f"{res['i_min_torque']:.2f}",   "-"),
        ("",           "Required min gear i_req", f"{res['i_req']:.2f}",            "-"),
        ("",           "Base speed at i_min",     f"{res['v_rm_at_i']:.2f}",      "m/s"),
        ("",           "Constant torque at v_inc","YES" if res["in_const_torque"] else "NO", ""),
        ("Validation", "Initial accel a_0",       f"{a_0:.2f}",                    "m/s^2"),
        ("",           "Power needed on slope",   f"{res['P_incline_req']/1e3:.2f}","kW"),
        ("",           "Meets P_rated limit",     "YES" if power_ok else "NO",      ""),
    ]


    line = "+" + "-" * 13 + "+" + "-" * 26 + "+" + "-" * 16 + "+" + "-" * 6 + "+"
    print(line)
    print(f"| {'Group':<11} | {'Quantity':<24} | {'Value':>14} | {'Unit':<4} |")
    print(line.replace("-", "="))
    for group, name, value, unit in rows:
        if group and group != "Incline":
            print(line)
        print(f"| {group:<11} | {name:<24} | {value:>14} | {unit:<4} |")
    print(line)

### ----------- Explore Vmax results ----------- ###

def print_vmax_results(selected, at_limit):
    v_target = selected["v_target"]
    print(f"\n--- Explore Vmax at {v_target:g} m/s ({v_target * 3.6:.1f} km/h) ---")
    print(f"Road load: {selected['F_req']:.1f} N, required power: {selected['P_req']/1e3:.3f} kW")
    print(f"Motor limit: {selected['n_max']:g} rpm. i* is the largest reduction allowed by RPM at the target.")
    print(f"{'Quantity':<28} {'Selected':>12} {'At i*':>12}")
    rows = [
        ("Gear ratio", "i"), ("Motor speed [rad/s]", "w_motor"),
        ("Motor speed [rpm]", "n_motor"), ("Required torque [Nm]", "T_req"),
        ("Available torque [Nm]", "T_available"), ("Available power [W]", "P_available"),
        ("Road-load limit [m/s]", "v_load"), ("RPM limit [m/s]", "v_rpm"),
        ("Top speed [m/s]", "v_top"), ("Initial accel. [m/s^2]", "a_0"),
        ("Time to target [s]", "t_req"),
    ]
    for label, key in rows:
        print(f"{label:<28} {selected[key]:>12.2f} {at_limit[key]:>12.2f}")
    for label, key in [("Sustains target speed", "meets_vmax"), ("Meets grade requirement", "grade_ok"),
                       (f"Reaches target in {target_t:g} s", "acceleration_ok")]:
        print(f"{label:<28} {'YES' if selected[key] else 'NO':>12} {'YES' if at_limit[key] else 'NO':>12}")


def plot_vmax(selected, at_limit):
    # Compare the traction curves up to each motor speed limit.
    fig, ax = plt.subplots(figsize=(10, 6))
    v_target = selected["v_target"]
    v_end = 1.1 * max(v_target, selected["v_top"], at_limit["v_top"])
    v = np.linspace(0, v_end, 400)
    ax.plot(v, F_RL(v, selected["m"], selected["A"]), color="black", label="Road load")
    for res, style in [(selected, "-"), (at_limit, "--")]:
        speeds = np.linspace(0, min(v_end, res["v_rpm"]), 400)
        force = res["P_m"] / np.maximum(speeds, res["v_rm"])
        line, = ax.plot(speeds, force, style, lw=2,
                        label=f"i = {res['i']:.2f}, top speed = {res['v_top']:.2f} m/s")
        if res["v_top"] > 0:
            ax.plot(res["v_top"], F_RL(res["v_top"], res["m"], res["A"]), "o", color=line.get_color())
    ax.axvline(v_target, color="gray", ls=":", label=f"Target = {v_target:g} m/s")
    ax.set(xlim=(0, v_end), yscale="log", xlabel="Vehicle speed [m/s]", ylabel="Force [N]",
           title="Available traction and road load")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    plt.show()

### ----------- Plot: v(t) and a(t) ----------- ###

def plot_acceleration(P_m, v_max, m, v_rm, A):
    # t(v) from the same integral as calc_t_f, evaluated up to each speed on a grid
    v = np.linspace(0, v_max, 300)
    t = np.array([calc_t_f(P_m, vi, m, v_rm, A) for vi in v])
    a = (P_m / np.maximum(v, v_rm) - F_RL(v, m, A)) / m  # Newton: (F_trac - F_RL) / m

    fig, ax_v = plt.subplots(figsize=(10, 6))
    ax_a = ax_v.twinx()
    ax_v.plot(t, v, color="tab:blue", lw=2, label="speed v(t)")
    ax_a.plot(t, a, color="tab:red", lw=2, label="acceleration a(t)")

    # regions: constant torque (0 -> v_rm), constant power (v_rm -> v_max)
    t_rm = calc_t_f(P_m, v_rm, m, v_rm, A) if v_rm < v_max else t[-1]
    ax_v.axvspan(0, t_rm, color="tab:green", alpha=0.12, label="constant torque (max force)")
    if v_rm < v_max:
        ax_v.axvspan(t_rm, t[-1], color="tab:orange", alpha=0.12, label="constant power (F = P/v)")
        ax_v.axhline(v_rm, color="gray", ls=":", label=f"v_rm = {v_rm:.2f} m/s")

    # requirements
    ax_v.axhline(max_v_req, color="tab:blue", ls="--", alpha=0.6, label=f"max_v_req = {max_v_req} m/s")
    ax_v.axvline(target_t, color="k", ls="--", alpha=0.6, label=f"target_t = {target_t} s")
    ax_a.axhline(max_a_req, color="tab:red", ls="--", alpha=0.6, label=f"avg a needed = {max_a_req:.2f} m/s²")
    ax_v.plot(t[-1], v[-1], "o", color="tab:blue")
    ax_v.annotate(f"  reached in {t[-1]:.2f} s", (t[-1], v[-1]), va="bottom")

    ax_v.set_xlim(0, max(t[-1], target_t) * 1.05)
    ax_v.set_ylim(0, v_max * 1.15)
    ax_a.set_ylim(0, a.max() * 1.15)
    ax_v.set_xlabel("time [s]")
    ax_v.set_ylabel("speed [m/s]", color="tab:blue")
    ax_a.set_ylabel("acceleration [m/s²]", color="tab:red")
    ax_v.set_title(f"0–{v_max} m/s with P = {P_m/1e3:.1f} kW, m = {m} kg, i_gear = {i_gear}")
    h1, l1 = ax_v.get_legend_handles_labels()
    h2, l2 = ax_a.get_legend_handles_labels()
    ax_v.legend(h1 + h2, l1 + l2, loc="lower right", fontsize=9)
    ax_v.grid(alpha=0.3)
    fig.tight_layout()
    plt.show()

### ----------- Compare motor combinations ----------- ###

def compare_motors(P_list, T_list, i_list, m=weight_full, A=A_stint):
    # every combination of power, torque and gear ratio
    combos = [(P, T, i) for P in P_list for T in T_list for i in i_list]
    names, stats = [], []
    fig_v, ax = plt.subplots(figsize=(10, 6))
    ax.set_prop_cycle(color=plt.cm.tab20.colors)  # default cycle repeats after 10 lines

    for P, T, i in combos:
        res = explore_vmax(P, T, i, m=m, A=A)
        v_rm_c = res["v_rm"]
        F_trac = lambda v: P / np.maximum(v, v_rm_c)  # max force at standstill, then P/v
        if F_trac(0) <= F_RL(0, m, A):
            print(f"skipped P={P/1e3:.1f} kW, T={T} Nm, i={i}: cannot overcome rolling resistance")
            continue
        v_top = res["v_top"]
        t_req = res["t_req"]
        a_max = res["a_0"]
        # steepest climb at the incline speed requirement: spare force lifts the vehicle
        sin_th = min((F_trac(max_incline_speed_req) - F_RL(max_incline_speed_req, m, A)) / (m * g), 1)
        grade = 100 * np.tan(np.arcsin(sin_th)) if max_incline_speed_req <= res["v_rpm"] else 0

        # Stop just short of force equilibrium, or at the RPM limit.
        v = np.linspace(0, min(0.99 * res["v_load"], res["v_rpm"]), 200)
        t = np.array([calc_t_f(P, vi, m, v_rm_c, A) for vi in v])
        name = f"{P/1e3:g} kW / {T:g} Nm / i={i:g}"
        ax.plot(t, v, lw=2, label=name)
        names.append(name)
        stats.append((v_top, t_req, a_max, grade, v_rm_c, F_trac(0)))

    ax.axhline(max_v_req, color="k", ls="--", alpha=0.6, label=f"max_v_req = {max_v_req} m/s")
    ax.axvline(target_t, color="k", ls=":", alpha=0.6, label=f"target_t = {target_t} s")
    ax.set_xlim(0, 4 * target_t)
    ax.set_xlabel("time [s]")
    ax.set_ylabel("speed [m/s]")
    ax.set_title(f"Speed curves, m = {m} kg")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig_v.tight_layout()

    # (title, unit, requirement, higher_is_better) - requirement None = info only
    metrics = [
        ("Top speed", "m/s", max_v_req, True),
        (f"Time to {max_v_req} m/s", "s", target_t, False),
        ("Max acceleration", "m/s²", max_a_req, True),
        (f"Max incline at {max_incline_speed_req} m/s", "%", max_incline_req, True),
        ("Base speed v_rm", "m/s", None, None),
        ("Max traction force", "N", None, None),
    ]
    stats = np.array(stats)
    fig_p, axes = plt.subplots(2, 3, figsize=(15, 8))
    x = np.arange(len(names))
    for k, (axk, (title, unit, req, higher)) in enumerate(zip(axes.flat, metrics)):
        vals = stats[:, k]
        shown = np.where(np.isfinite(vals), vals, 0)  # inf time = never reaches v_req
        if req is None:
            colors = "tab:gray"
        else:
            ok = vals >= req if higher else vals <= req
            colors = np.where(ok, "tab:green", "tab:red")
            axk.axhline(req, color="k", ls="--", alpha=0.6, label=f"requirement {req:g} {unit}")
            axk.legend(fontsize=8)
        axk.bar(x, shown, color=colors)
        for xi, val in zip(x, vals):
            axk.annotate(f"{val:.3g}" if np.isfinite(val) else "never", (xi, shown[xi]),
                         ha="center", va="bottom", fontsize=8)
        axk.set_title(title)
        axk.set_ylabel(unit)
        axk.set_xticks(x, names, rotation=45, ha="right", fontsize=8)
        axk.grid(axis="y", alpha=0.3)
    fig_p.suptitle("green = meets requirement, red = fails, gray = info")
    fig_p.tight_layout()
    plt.show()

if __name__ == "__main__":
    selected = explore_vmax()
    at_limit = explore_vmax(i=selected["i_star"])
    if np.isfinite(selected["t_req"]):
        plot_acceleration(P_rated, max_v_req, weight_full, v_rm, A_stint)
    print_results(P_rated, max_v_req, target_t, weight_full, v_rm, A_stint, t_with_motor=selected["t_req"])
    compare_motors([3e3, 5e3, 7e3], [150, 300], [1, 2])
    print_gradability_results(max_incline_req, max_incline_speed_req, weight_full, A_stint, T_rated, P_rated, w_base, wheel_d)
    print_vmax_results(selected, at_limit)
    plot_vmax(selected, at_limit)

    ### ----------- Battery Results ----------- ###
    print("\n--- Battery Results ---")
    P_elec = battery_cruise_power(max_v_req, weight_full, A_stint, eta_drive, P_aux)
    E_nominal = battery_energy_required(P_elec, max_range_req, max_v_req, DoD)
    P_bat = battery_power_required(P_rated, eta_drive, P_aux)
    m_energy = battery_mass_energy(E_nominal, e_spec)
    m_power = battery_mass_power(P_bat, p_spec)
    m_bat = battery_mass(m_energy, m_power)
    print(f"Battery cruise power: {P_elec:.2f} W")
    print(f"Required battery capacity: {E_nominal:.2f} Wh")
    print(f"Required battery power: {P_bat:.2f} W")
    print(f"Battery mass (energy): {m_energy:.2f} kg")
    print(f"Battery mass (power): {m_power:.2f} kg")
    print(f"Selected battery mass: {m_bat:.2f} kg")
    print(f"Selected battery capacity: {battery_capacity(m_bat, e_spec):.2f} Wh")
    print(f"Cells in series: {battery_cells_series(V_system, V_cell)}")

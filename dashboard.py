import streamlit as st, numpy as np, plotly.graph_objects as go
from stint_model import calc_power_for_acceleration, calc_required_power_for_vmax, F_RL, calc_gear_ratio_for_gradability


### set up all variable sliders we need

##########################################################################
###                      SET PARAMETERS                                ###
###                                                                    ###
##########################################################################

### ----------- Constants ----------- ###

g = 9.81 #gravitational constant
c_d = 0.9 #drag coefficient
rho = 1.2 #density of air
c_rr = 0.015 #rolling resistance coefficient (assumed, check tyres)


### ----------- Stint Requirements ----------- ###

max_v_req = 5.56 #m/s
target_t = 5 #time to reach max speed (acceleration req) #s
max_range_req = 25e3 #m
max_hybrid_range_req = 50e3 #m
max_incline_req = 10 #%
max_incline_speed_req = 1.39 #m/s

with st.sidebar.expander("Requirements", expanded=False):
    with st.container(gap="small"):
        max_v_req_slider = st.slider("Maximum velocity [m/s]", 0.5, 10.0, max_v_req)  # min > 0: model divides by v_max
        st.caption(f"= {max_v_req_slider * 3.6:.1f} km/h")
        target_t_slider = st.slider("Time to max velocity [s]", 1, 20, target_t)
        st.caption(f"0–{max_v_req_slider * 3.6:.1f} km/h in {target_t_slider} s")
        # sliders show km, variables stay in m for the model
        max_range_req_slider = st.slider("Electric range [km]", 5.0, 100.0, max_range_req / 1e3, step=1.0) * 1e3
        max_hybrid_range_req_slider = st.slider("Hybrid range [km]", 10.0, 200.0, max_hybrid_range_req / 1e3, step=1.0) * 1e3
        max_incline_req_slider = st.slider("Maximum incline [%]", 0, 30, max_incline_req)
        max_incline_speed_req_slider = st.slider("Speed on max incline [m/s]", 0.0, 5.0, max_incline_speed_req)
        st.caption(f"= {max_incline_speed_req_slider * 3.6:.1f} km/h")

### ----------- Stint design variables ----------- ###

weight_empty = 300 #kg
weight_full = 660 #kg
wheel_d = 0.4 #m
A_stint = 1.77 #m^2 - official stint frontal area

with st.sidebar.expander("Design parameters", expanded=False):
    with st.container(gap="small"):
        weigth_slider = st.slider("Mass [kg]", weight_empty, weight_full, weight_full)
        wheel_d_slider = st.slider("Wheel diameter [m]", 0.1, 1.0, wheel_d)
        A_stint_slider = st.slider("Frontal Area [m²]", 1.0, 2.0, A_stint)
        

##########################################################################
###                   OPTIMIZE PARAMETERS                              ###
##########################################################################

### ----------- Motor Selection ----------- ###

P_rated = 5e3 # Max power motor can deliver - W
T_rated = 300 #Max torque motor can deliver - Nm
n_max = 6000 # Motor speed limit [rpm], slide 24 example. Replace with the selected motor's limit.

with st.sidebar.expander("Motor selection", expanded=False):
    with st.container(gap="small"):
        P_rated_slider = st.slider("Rated power [kW]", 1.0, 20.0, P_rated / 1e3, step=0.1) * 1e3  # slider in kW, variable in W
        T_rated_slider = st.slider("Rated torque [Nm]", 50, 600, T_rated, step=10)
        n_max_slider = st.slider("Max motor speed [rpm]", 1000, 12000, n_max, step=100)

### ----------- Drivetrain ----------- ###

i_gear = 1.0 # motor speed / wheel speed (reciprocal of the ratio in slides 19-24)
eta_drive = 0.85         # Total drivetrain efficiency [-]

with st.sidebar.expander("Drivetrain", expanded=False):
    with st.container(gap="small"):
        i_gear_slider = st.slider("Gear ratio (motor / wheel speed) [-]", 0.5, 20.0, i_gear, step=0.1)
        eta_drive_slider = st.slider("Drivetrain efficiency [-]", 0.50, 1.00, eta_drive, step=0.01)

### ----------- Battery Selection ----------- ###

battery_type = "LiFePO4"  # Battery chemistry
V_system = 80            # Nominal system voltage [V]
V_cell = 3.2             # Nominal cell voltage [V]
e_spec = 100             # Specific energy [Wh/kg]
p_spec = 200             # Specific power [W/kg]

DoD = 0.60               # Depth of discharge (20-80% SoC) [-]
P_aux = 100              # Auxiliary power consumption [W]

with st.sidebar.expander("Battery selection", expanded=False):
    with st.container(gap="small"):
        battery_type_select = st.selectbox("Chemistry", ["LiFePO4"], index=0)
        V_system_slider = st.slider("System voltage [V]", 12, 120, V_system, step=4)
        V_cell_slider = st.slider("Cell voltage [V]", 1.8, 4.2, V_cell, step=0.1)
        st.caption(f"≈ {V_system_slider / V_cell_slider:.0f} cells in series")
        e_spec_slider = st.slider("Specific energy [Wh/kg]", 20, 300, e_spec, step=5)
        p_spec_slider = st.slider("Specific power [W/kg]", 50, 2000, p_spec, step=10)
        DoD_slider = st.slider("Depth of discharge [-]", 0.10, 1.00, DoD, step=0.05)
        P_aux_slider = st.slider("Auxiliary power [W]", 0, 500, P_aux, step=10)


##########################################################################
###                   STANDARD PARAMETERS CALCULATIONS                           ###
##########################################################################

# Motor
w_base = P_rated_slider / T_rated_slider # Base speed is the motor speed at which the back-EMF has risen to the maximum voltage the supply (battery or inverter) can deliver while the motor runs at full flux. I
v_rm = (w_base * wheel_d_slider / 2) / i_gear_slider # v_rm is the vehicle speed at which the motor reaches its rated (base) speed.

# Speed
max_a_req = max_v_req_slider / target_t_slider # acceleration needed to reach top speed in time



##########################################################################
###                   Dashboard calculations                                        ###
##########################################################################
power_acc = calc_power_for_acceleration(max_v_req_slider, target_t_slider, weigth_slider, v_rm, A_stint_slider)
power_v_max = calc_required_power_for_vmax(weigth_slider, A_stint_slider, max_v_req_slider, v_rm)

# motor curve calculations
rpm = np.linspace(1, n_max_slider, 300) #rotations/minute
w = rpm * 2 * np.pi / 60 #rad/s
T_model = np.minimum(T_rated_slider, P_rated_slider / w) #torque y-axis, as long if torque is above P_rated/w that is the value
# Requirement points, as motor speed and motor torque through wheel + gear (same as stint_model, no losses)
r_wheel = wheel_d_slider / 2
#convert motor speed to vehicle speed. 
to_rpm = lambda v: v / r_wheel * i_gear_slider * 60 / (2 * np.pi)
#torque needed for top speed
T_top = F_RL(max_v_req_slider, weigth_slider, A_stint_slider) * r_wheel / i_gear_slider
#dictonary of gradibility
grad = calc_gear_ratio_for_gradability(max_incline_req_slider, max_incline_speed_req_slider, weigth_slider,
                                       A_stint_slider, wheel_d_slider, T_rated_slider, w_base)
#convert torque needed to overcome drag + gravity to torque at wheel
T_inc = grad["T_TR"] / i_gear_slider  # T_TR is wheel torque; gear divides it down to motor torque



















c1, c2, c3 = st.columns(3)
c1.metric(f"Power for 0–{max_v_req_slider * 3.6:.1f} km/h in {target_t_slider} s", f"{power_acc / 1e3:.2f} kW", border=True)
c2.metric(f"Power for top speed: {max_v_req_slider * 3.6:.1f} km/h", f"{power_v_max / 1e3:.2f} kW", border=True)

fig_motor = go.Figure()
fig_motor.add_trace(go.Scatter(x=rpm, y=T_model, name="Motor torque [Nm]"))
fig_motor.add_trace(go.Scatter(x=rpm, y=T_model * w / 1e3, name="Motor power [kW]"))

fig_motor.add_trace(go.Scatter(x=[to_rpm(max_v_req_slider), to_rpm(max_incline_speed_req_slider)], y=[T_top, T_inc],
                               mode="markers+text", text=["Top speed", f"{max_incline_req_slider}% incline"], textposition="top center",
                               marker=dict(size=12, symbol="circle", line=dict(width=2, color="white")), name="Required torque [Nm]"))

# Shade the two motor regions, split at base speed (where T_rated meets P_rated / ω)
rpm_base = w_base * 60 / (2 * np.pi)
fig_motor.add_vrect(x0=0, x1=rpm_base, fillcolor="royalblue", opacity=0.12, line_width=0, layer="below",
                    annotation_text="Constant torque", annotation_position="top left")
fig_motor.add_vrect(x0=rpm_base, x1=n_max_slider, fillcolor="orange", opacity=0.12, line_width=0, layer="below",
                    annotation_text="Constant power", annotation_position="top right")

fig_motor.update_layout(title="Motor curve vs requirements", xaxis_title="Motor speed [rpm]",
                        yaxis_title="Torque [Nm] / Power [kW]", legend=dict(orientation="h", y=-0.2))
st.plotly_chart(fig_motor)



# v = np.linspace(0, 10, 200)  # m/s; Stint top speed req is 5.56
# fig = go.Figure(go.Scatter(x=v, y=F_RL(v, m, A)))  # F_RL is numpy-safe, no loop needed
# fig.update_layout(xaxis_title="Speed [m/s]", yaxis_title="Road load [N]")
# st.plotly_chart(fig)
# ature
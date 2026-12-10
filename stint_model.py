### ----------- Stint variables ----------- ###

weight_empty = 300 #kg
weight_full = 660 #kg
wheel_d = 0.4 #m

### ----------- Stint Requirements ----------- ###

max_v_req = 5.56 #m/s
max_a_req = 1 #m/s^2
max_range_req = 25 * 10^3 #m
max_hybrid_range_req = 50 * 10^3 #m
max_incline_req = 10 #%
max_incline_speed_req = 1.39 #m/s^2

### ----------- To optimize ----------- ###

A = 0 #m^2

### ----------- CALCULATE REQUIRED POWER FOR ACCELERATION ----------- ###
def calc_power_for_acceleration(a_req, m, v_rm, A):
    
    
    

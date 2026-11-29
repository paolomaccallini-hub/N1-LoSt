# file name: Model_Me_6_1.py
#
script_ver = "6_1"
#
# This script models my response to heat using an enzymatic reaction model.
# The rate of the reaction is assumed to be the score.
# The substrate is assumed to be depleted by phisical activity. 
# The substrate is also assumed to degrade over time.
# The production of the substrate is increased by cold.
# There is also a constant substrate production, independent of cold.
# The measures are scaled between 4 and 6 to match the score range.
#
from datetime import datetime # date and time functions
import os # functions for interacting with the operating system
import pandas as pd # dataframes similar to R
import matplotlib.pyplot as plt # a plotting library
import numpy as np # arrays and matrices
from scipy.integrate import solve_ivp # ODEs solver
from scipy.optimize import minimize # parameter optimization
from sklearn.preprocessing import PolynomialFeatures # polynomial regression
from sklearn.linear_model import LinearRegression # linear regression model
#
# What are you going to use as heat measure? TG, TA, MRT?
#
heat_col = "TG"
#
# What are you going to use as activity measure?
#
activity_col = "Work.a"
#
# Indicate starting and ending timestamps
#
# startTS = datetime.strptime("2021-12-07", "%Y-%m-%d") # start date of Bresser data
# startTS = datetime.strptime("2023-01-01", "%Y-%m-%d") # start date of activity data
startTS = datetime.strptime("2024-01-29", "%Y-%m-%d") # start date of black globe data
endTS = datetime.strptime("2026-10-30", "%Y-%m-%d")
#
# How many parameters do you want to optimize?
#
parNum = 9 # k1, k_1, k2, k3, k4, Si_1, Si_2, S0, E0
#
# Function for irreversible enzymatic reaction
#
def enzymatic_irr(t, y, k1, k_1, k2, k3, k4, Si_1, Si_2):
    Etot = np.interp(t, t_grid, heat_arr)
    Work = np.interp(t, t_grid, act_arr)
    S, E = y[1], y[2]
    ES = Etot - E
    return np.array([k2*ES,
                     -k1*E*S + k_1*ES + Si_1 + Si_2/Etot - k3*Work - k4*S,
                     -k1*E*S + k_1*ES + k2*ES])
#
# Function for ODE solution and parameters fit
#
def loss(params):
    #
    # Unpack parameters
    #  
    k1, k_1, k2, k3, k4, Si_1, Si_2, S0, E0 = params
    #
    # Define the parameters to pass into the model
    #
    kinetic_params = [k1, k_1, k2, k3, k4, Si_1, Si_2]
    #
    # Set initial conditions from parameters
    #
    y0 = [0, S0, E0] # initial product and substrate
    #
    # Numeric integration
    #
    sol = solve_ivp(enzymatic_irr, (t_grid[0], t_grid[-1]), y0, t_eval=t_grid,
                    method="LSODA", args=(k1, k_1, k2, k3, k4, Si_1, Si_2))
    #
    if not sol.success:
        return np.inf
    #
    ES = heat_arr - sol.y[2] # bound enzyme
    dPdt = k2*ES  # rate of change of product with respect to time
    # dPdt[dPdt<4] = 4 # the score cannot be below 4
    # dPdt[dPdt>6] = 6 # the score cannot be above 6 
    #
    # Calculate the sum of squared residuals (SSR)
    #
    SSR = np.mean((dPdt - mydata['Score_m']) ** 2) # sum of squared residuals
    #
    # Print the iteration number, parameters, and SSR
    #
    if counter[0] % 100 == 0:
        print(f"Iteration {counter[0]} | SSR: {SSR}")
    counter[0] += 1
    #
    return SSR
#
# Change the directory, to the folder of the script
#
script_dir = os.path.dirname(os.path.abspath(__file__))
print(f"script_dir: {script_dir}")
os.chdir(script_dir)
#
# Create directory for output if it does not exist
#
plot_dir = os.path.join(script_dir, "Output", "Study_Model_Me")
if not os.path.exists(plot_dir):
    os.makedirs(plot_dir)
#
# Log file: one line per event, with date and time
#
log_file = os.path.join(script_dir, "Output", "Study_Model_Me", f"Model_Me_{script_ver}_{heat_col}_{activity_col}.log")
#
def log(message):
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    with open(log_file, "a", encoding="utf-8") as f:
        f.write(f"{stamp} | {message}\n")
#
run_start = datetime.now()
log(f"Run started (heat: {heat_col}, activity: {activity_col}, data from {startTS:%Y-%m-%d} to {endTS:%Y-%m-%d})")
#
# Read experimental data 
#
file_path = os.path.join(script_dir,'Output','all_daily_data.csv')
mydata = pd.read_csv(file_path)
mydata['date'] = mydata["date"].astype(int)
print(mydata.head())
#
# Keep only the columns we need
#
mydata = mydata[['date', heat_col, activity_col, 'Score_m']]
print(mydata.head())
#
# Select starting and ending timestamps
#
startTS = int(startTS.timestamp())
endTS = int(endTS.timestamp())
#
# Now, keep only datapoints between these two dates
#
mydata = mydata[(mydata['date'] >= startTS) & (mydata['date'] <= endTS)]
print(mydata.head())
#
# Count missing data percentage
#
missing_data = mydata.iloc[:,1:].isna().sum().sum()
total_data = mydata.shape[0]*mydata.shape[1] 
missing_data = (missing_data / total_data) * 100
print("Missing data percentage:", missing_data)
#
# Interpolate missing data
#
mydata=mydata.interpolate(method='linear', limit_direction='both')
#
# Scale heat_col and activity_col between 4 and 5, using the range of the data
# (the same references are reused in the simulations)
#
ref_min = {col: mydata[col].min() for col in [heat_col, activity_col]}
ref_max = {col: mydata[col].max() for col in [heat_col, activity_col]}
for col in [heat_col, activity_col]:
    mydata[col] = 4 + (mydata[col] - ref_min[col])/(ref_max[col] - ref_min[col])
#
# Add a column for time 
#
mydata["time"] = list(range(0,mydata.shape[0]))
print(mydata.head())
#
# Arrays for time, heat, and activity to pass to the ODE solver and optimization function
#
t_grid = mydata["time"].to_numpy(dtype=float)
heat_arr = mydata[heat_col].to_numpy(dtype=float)
act_arr = mydata[activity_col].to_numpy(dtype=float)
#
# Optimization
#
Etot0 = heat_arr[0] # total enzyme on the first day
bounds = [(0, None)]*(parNum - 1) + [(0, Etot0)] # E0 between 0 and Etot(0)
print(bounds)
#
# path to the results file
#
results_name = "Model_Me_"+script_ver+"_"+heat_col+"_"+activity_col+".csv"
results_file = os.path.join(script_dir, "Output","Study_Model_Me", results_name)
#
# Load previous results if file exists
#
if os.path.exists(results_file):
    myresults = pd.read_csv(results_file)
else:
    myresults = pd.DataFrame(columns=['k1','k_1','k2','k3', 'k4','Si_1', 'Si_2', 'S0','E0','SSR',   # optimized parameters
                                      'ik1','ik_1','ik2','ik3', 'ik4','iSi_1','iSi_2','iS0','iE0']) # initial guess parameters
    myresults.to_csv(results_file, index=False)
#
for k1 in np.array([1,10]):
    for k_1 in np.array([1,10]):
        for k2 in np.array([1,10]):
            for k3 in np.array([1,10]):
                for k4 in np.array([1,10]):
                    for Si_1 in np.array([1,10]):
                        for Si_2 in np.array([1,10]):
                            for S0 in np.array([1,10]):
                                for E0 in np.array([0.5])*Etot0:
                                    initial_guess = [k1, k_1, k2, k3, k4,Si_1, Si_2, S0, E0]
                                    myresults = pd.read_csv(results_file)  # read previous results
                                    #
                                    # check if the parameters already exist in previous results
                                    #
                                    already_done = False
                                    for row in range(myresults.shape[0]):
                                        if (k1 == myresults['ik1'].iloc[row] and
                                            k_1 == myresults['ik_1'].iloc[row] and
                                            k2 == myresults['ik2'].iloc[row] and
                                            k3 == myresults['ik3'].iloc[row] and
                                            k4 == myresults['ik4'].iloc[row] and
                                            Si_1 == myresults['iSi_1'].iloc[row] and
                                            Si_2 == myresults['iSi_2'].iloc[row] and
                                            S0 == myresults['iS0'].iloc[row] and
                                            E0 == myresults['iE0'].iloc[row]):
                                            already_done = True
                                            break
                                    #
                                    if already_done:
                                        print(f"Skipping already done parameters: {initial_guess}")
                                        continue
                                    #
                                    print(f"Optimizing parameters: {initial_guess}")
                                    counter = [1]  # counter for iterations
                                    result = minimize(
                                        loss,
                                        initial_guess,
                                        method="Nelder-Mead",
                                        bounds=bounds,
                                        options={'maxiter': 1000, 'xatol': 1e-5, 'fatol': 0.05, 'disp': True}
                                    )
                                    #
                                    if result.success:
                                        new_row = {
                                            "k1": result.x[0],
                                            "k_1": result.x[1],
                                            "k2": result.x[2],
                                            "k3": result.x[3],
                                            "k4": result.x[4],
                                            "Si_1": result.x[5],
                                            "Si_2": result.x[6],
                                            "S0": result.x[7],
                                            "E0": result.x[8],
                                            "SSR": result.fun,
                                            "ik1": k1,
                                            "ik_1": k_1,
                                            "ik2": k2,
                                            "ik3": k3,
                                            "ik4": k4,
                                            "iSi_1": Si_1,
                                            "iSi_2": Si_2,
                                            "iS0": S0,
                                            "iE0": E0
                                        }
                                    else:
                                        new_row = {
                                            "k1": None,
                                            "k_1": None,
                                            "k2": None,
                                            "k3": None,
                                            "k4": None,
                                            "Si_1": None,
                                            "Si_2": None,
                                            "S0": None,
                                            "E0": None,
                                            "SSR": None,
                                            "ik1": k1,
                                            "ik_1": k_1,
                                            "ik2": k2,
                                            "ik3": k3,
                                            "ik4": k4,
                                            "iSi_1": Si_1,
                                            "iSi_2": Si_2,
                                            "iS0": S0,
                                            "iE0": E0
                                        }
                                    #
                                    # Add new row to previous results and save to CSV
                                    #
                                    myresults = pd.concat([myresults, pd.DataFrame([new_row])], ignore_index=True)
                                    myresults.to_csv(results_file, index=False)
                                    fitted_params = result.x
                                    print("New parameters found:")
                                    print("Optimized parameters:", fitted_params)
                                    print("SSR:", result.fun)
#
# Rank by best SSR (sum of squared residuals)
#
myresults = pd.read_csv(results_file)
myresults = myresults.drop_duplicates(['k1', 'k_1', 'k2', 'k3', 'k4', 'Si_1', 'Si_2', 'S0', 'E0'], keep='first')
myresults = myresults.sort_values(by='SSR',ascending=True)  # rank the SSR values
myresults = myresults.dropna()  # drop rows with NaN values
#
# Filter by k3
#
# myresults = myresults[myresults['k3'] > 0]  # k3 must be strictly positive
#
# Create directory for plots if it does not exist
#
plot_dir = os.path.join(script_dir, "Output", "Study_Model_Me", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}")
if not os.path.exists(plot_dir):
    os.makedirs(plot_dir)
#
# Plot output only for top results
#
Ntop = 30  # number of top results to plot
for index in range(min(Ntop, myresults.shape[0])):
    print(f"Plotting result for SSR {myresults['SSR'].iloc[index]}")
    #
    fitted_params = myresults.iloc[index][['k1', 'k_1', 'k2', 'k3', 'k4', 'Si_1', 'Si_2', 'S0', 'E0']].values
    fitted_params = np.array(fitted_params, dtype=float)  # convert to float
    k1, k_1, k2, k3, k4, Si_1, Si_2, S0, E0 = fitted_params
    kinetic_params = [k1, k_1, k2, k3, k4,Si_1, Si_2]
    y0 = [0, S0, E0]  # initial product, substrate, and free enzyme
    sol = solve_ivp(enzymatic_irr, (t_grid[0], t_grid[-1]), y0, t_eval=t_grid,
                    method="LSODA", args=(k1, k_1, k2, k3, k4, Si_1, Si_2))
    #
    product = sol.y[0]
    substrate = sol.y[1]
    E = sol.y[2] # free enzyme
    ES = heat_arr - E # bound enzyme
    rate = k2*ES # predicted score
    mydata['rate'] = rate
    mydata['E'] = E
    mydata['ES'] = ES
    mydata['substrate'] = substrate
    mydata['Etot'] = E+ES
    #
    # Correct first value of rate to match the first value of data
    #
    mydata['rate'].iloc[0] = mydata['Score_m'].iloc[0] 
    #
    # Save the results for the best model 
    #
    if index == 0:
        mybestdata = mydata[['date', 'rate', 'Etot', 'substrate']]
        best_model_file = os.path.join(script_dir,"Output","Study_Model_Me", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}_data.csv")
        mybestdata.to_csv(best_model_file, index=False)
    #
    # Scale time series
    #
    mydata_scaled = mydata.copy()
    for col in [heat_col, 'substrate', 'E', 'ES', activity_col]:
        mydata_scaled[col] = 4 + (mydata[col] - min(mydata[col]))/(max(mydata[col]) - min(mydata[col]))
    #
    # Moving mean
    #
    nd = 10
    for col in ['Score_m', heat_col, 'substrate', 'rate', 'E', 'ES', activity_col]:
        mydata_scaled[col] = mydata_scaled[col].rolling(window=nd,min_periods=1,center=True).mean()
    print(mydata_scaled.head())
    #
    # Prepare parameter text for the plot
    #
    best_params = myresults.iloc[index][['k1','k_1','k2','k3','k4','Si_1','Si_2','S0','E0']].to_numpy()
    k1, k_1, k2, k3, k4,Si_1, Si_2, S0, E0 = best_params
    param_text = f"k1={k1:.3f}, k_1={k_1:.3f}, k2={k2:.3f}, k3={k3:.3f}, k4={k4:.3f}\n" \
                 f"Si_1={Si_1:.3f}, Si_2={Si_2:.3f}\n" \
                 f"S0={S0:.3f}, E0={E0:.3f}"
    #
    # Plot
    #
    plt.figure(figsize=(18,6))
    plt.plot(mydata_scaled['time'],mydata_scaled[heat_col],label=heat_col)
    plt.plot(mydata_scaled['time'],mydata_scaled['substrate'],label="Substrate",color='blue')
    plt.plot(mydata_scaled['time'],mydata_scaled[activity_col],label="Physical activity")
    plt.plot(mydata_scaled['time'],mydata_scaled['E'],label="Free enzyme")
    plt.plot(mydata_scaled['time'],mydata_scaled['rate'],label="Predicted Score",color='red', linestyle='-',linewidth=2 )
    plt.plot(mydata_scaled['time'],mydata_scaled['Score_m'],label="Observed Score",color='black',linestyle='-',linewidth=2)
    plt.annotate(param_text, xy=(0.01, 0.99), xycoords='axes fraction', fontsize=10,
             verticalalignment='top', horizontalalignment='left', bbox=dict(boxstyle="round", alpha=0.3))
    plt.legend()  
    plt.xlabel("Days")
    plt.ylabel("Value")
    plt.title("Model vs Observed Data")
    plt.grid(True)
    plt.tight_layout()
    #
    # Save the plot
    #
    plot_path = os.path.join(script_dir, "Output", "Study_Model_Me", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}_{index}.png")
    plt.savefig(plot_path, dpi=300)
    plt.close()
#
# Prepare input data for simulation
#
for N_cold in np.array([3, 4, 5, 6, 7, 8, 9, 10, 20, 30]): # days of cold
    N_hot = 30 # days of hot
    total_days = N_cold + N_hot
    TG_cold = 20.0
    TG_hot = 30.0
    tgrid = np.arange(total_days) # time grid for the simulation
    TG_series = np.array([TG_cold]*N_cold + [TG_hot]*N_hot, dtype=float)
    activity_series = np.zeros(total_days)
    mydata_sim = pd.DataFrame({
        'time': tgrid,          # simulation time steps
        heat_col: TG_series,        # thermal input
        activity_col: activity_series
    })
    #
    # Scale heat_col and activity_col with the references of the fitted data
    #
    for col in [heat_col, activity_col]:
        mydata_sim[col] = 4 + (mydata_sim[col] - ref_min[col])/(ref_max[col] - ref_min[col])
    #
    # Read best parameters for simulation of cold cycle
    #
    print(f"Plotting result for simulated input parameters")
    fitted_params = myresults.iloc[0][['k1', 'k_1', 'k2', 'k3', 'k4', 'Si_1', 'Si_2', 'S0', 'E0']].values
    fitted_params = np.array(fitted_params, dtype=float)  # convert to float
    k1, k_1, k2, k3, k4,Si_1, Si_2, S0, E0 = fitted_params
    kinetic_params = [k1, k_1, k2, k3, k4, Si_1, Si_2]
    S0 = 0 # start with no substrate
    E0 = mydata_sim[heat_col].iloc[0] # free enzyme equal to total enzyme at start
    y0 = [0, S0, E0]  # initial product, substrate, and free enzyme
    #
    # Arrays for time, heat, and activity to pass to the ODE solver and optimization function
    #
    t_grid = mydata_sim["time"].to_numpy(dtype=float)
    heat_arr = mydata_sim[heat_col].to_numpy(dtype=float)
    act_arr = mydata_sim[activity_col].to_numpy(dtype=float)
    #
    # Find the solution
    #
    sol = solve_ivp(enzymatic_irr, (t_grid[0], t_grid[-1]), y0, t_eval=t_grid,
                    method="LSODA", args=(k1, k_1, k2, k3, k4, Si_1, Si_2))
    #
    product = sol.y[0]
    substrate = sol.y[1]
    E = sol.y[2] # free enzyme
    ES = heat_arr - E # bound enzyme
    rate = k2*ES # predicted score
    #
    rate = np.array(rate)
    rate[rate < 4] = 4  # the score cannot be below 4
    rate[rate > 6] = 6  # the score cannot be above 6
    mydata_sim['rate'] = rate
    mydata_sim['E'] = E
    mydata_sim['ES'] = ES
    mydata_sim['substrate'] = substrate
    #
    # Scale time series
    #
    mydata_scaled = mydata_sim.copy()
    for col in [heat_col, 'substrate', 'E', 'ES', activity_col]:
        mydata_scaled[col] = 4+2*(mydata_sim[col] - min(mydata_sim[col]))/(max(mydata_sim[col]) - min(mydata_sim[col]))
    #
    # Moving mean
    #
    nd = 1
    for col in [heat_col, 'substrate', 'rate', 'E', 'ES', activity_col]:
        mydata_scaled[col] = mydata_scaled[col].rolling(window=nd,min_periods=1,center=True).mean()
    print(mydata_scaled.head())
    #
    # Prepare parameter text for the plot
    #
    param_text = f"k1={k1:.3f}, k_1={k_1:.3f}, k2={k2:.3f}, k3={k3:.3f}, k4={k4:.3f}\n" \
                f"Si_1={Si_1:.3f}, Si_2={Si_2:.3f}\n" \
                f"S0={S0:.3f}, E0={E0:.3f}"
    #
    # Plot
    #
    plt.figure(figsize=(18,6))
    plt.plot(mydata_scaled['time'],mydata_scaled[heat_col],label=heat_col)
    plt.plot(mydata_scaled['time'],mydata_scaled['substrate'],label="Substrate",color='blue')
    plt.plot(mydata_scaled['time'],mydata_scaled[activity_col],label="Physical activity")
    plt.plot(mydata_scaled['time'],mydata_scaled['E'],label="Free enzyme")
    plt.plot(mydata_scaled['time'],mydata_scaled['rate'],label="Predicted Score",color='red', linestyle='-',linewidth=2 )
    plt.annotate(param_text, xy=(0.01, 0.99), xycoords='axes fraction', fontsize=10,
            verticalalignment='top', horizontalalignment='left', bbox=dict(boxstyle="round", alpha=0.3))
    plt.legend()  
    plt.xlabel("Days")
    plt.ylabel("Value")
    plt.title("Simulated cold cycle followed by hot cycle")
    plt.grid(True)
    plt.tight_layout()
    #
    # Create directory for plots if it does not exist
    #
    plot_dir = os.path.join(script_dir, "Output", "Study_Model_Me", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}")
    if not os.path.exists(plot_dir):
        os.makedirs(plot_dir)
    #
    # Save the plot
    #
    plot_path = os.path.join(script_dir, "Output", "Study_Model_Me", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}", f"Model_Me_{script_ver}_BestFit_{heat_col}_{activity_col}_cycle_{N_cold}_{TG_cold}_{TG_hot}.png")
    plt.savefig(plot_path, dpi=300)
    plt.close()
#
# End of run
#
duration = datetime.now() - run_start
log(f"Run finished (duration {str(duration).split('.')[0]})")
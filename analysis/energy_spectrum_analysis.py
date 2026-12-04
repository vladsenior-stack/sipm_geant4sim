

import argparse
import glob
import re
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit
import numpy as np

def is_float(s):
    try:
        float(s)
        return True
    except ValueError:
        return False
    
def gaussian(x, A, mu, sigma):
    return A * np.exp(-(x - mu)**2 / (2 * sigma**2))


parser = argparse.ArgumentParser(description="Process and upload a data file.")

# Add arguments
parser.add_argument("-f", "--f", type=str, help="Input file list")
parser.add_argument("-d", "--d", type=str, help="Input directory")

# Changed from single run to multi run for comparison plot generation
parser.add_argument("-r", "--r", type=str, help="Run list")
parser.add_argument("-ll", "--ll", type=str, help="Label list")


args = parser.parse_args()
directory = args.d
run_list = args.r.split(",")
try:
    label_list = args.ll.split(",")
except:
    label_list = ["default_label"] * len(run_list)
file_list = args.f.split(",")
#abs_path = "/home/vlad/Documents/KRANOS/Data/"
abs_path = "/home/vlad/Documents/" + directory


# Sort the files in chunk order if it is not simulation data. I think in fact we dont do this anymore
# Anyway this part of the coe is by now depricated. The code structure changed somewhat
# It will need to be changed to accomodate data to simulation comparison
'''
if run_number != 999:
    csv_list = sorted(csv_list, key=lambda f: int(f.split("-")[-1]))
'''




# I save all the processed data in a list of pandas DFs.
pd_data_list = []
for file_name in file_list:
    print(file_name)
    rel_path = abs_path + file_name + "/"
    for run_number in run_list:
        # Find all .csv chunked files
        print(rel_path +  "Run" + str(run_number) + "_list.csv*")
        csv_list = glob.glob(rel_path +  "Run" + str(run_number) + "_list.csv*")

        # Save the data into a pandas data frame object
        pd_data = []

        file_num = 0
        for file in csv_list:
            file_num+=1 
            # Some Data sets are huge. This ensures that there is no data set too large for the memory
            if file_num >40: 
                break
            print("Analyzing file: "  + file)
            line_counter = 0
            with open(file, 'r') as f:
                for line in f:
                    line_counter+=1
                    # This also does the same as above but for files that didnt get chuncked
                    if line_counter > 15000000:
                        break
                    line = line.strip()
                    # Skip empty lines and headers
                    if line and is_float(line.split(",")[0]) and len(line.split(",")) >= 9 and line.split(",")[-1] != "":  
                        #print(line)
                        parts = line.split(",")
                        # Convert to appropriate types (float for timestamp, int for rest)
                        #Currently cant mix simulation and data in same canvas
                        if run_number == "999":
                            parsed = [
                                float(parts[0]),                        
                                int(parts[1]),                          
                                int(parts[2]),
                                int(parts[3]),
                                parts[4],                       
                                int(parts[5]),
                                parts[6],                       
                                int(parts[7]),
                                int(parts[8]),
                                float(parts[9]),
                                float(parts[10])
                            ]
                        else:
                            parsed = [
                                float(parts[0]),                        
                                int(parts[1]),                          
                                int(parts[2]),
                                int(parts[3]),
                                parts[4],                       
                                int(parts[5]),
                                parts[6],                       
                                int(parts[7]),
                                int(parts[8])
                            ]                            
                        pd_data.append(parsed)
        pd_data_list.append(pd_data)
        # Extract the telemetry per run. Currently not appropriate for multi run implementation. Make several lists for each value.
        """
        run_info_path = abs_path + "Run" + str(run_number) + "_Info.txt"
        with open(run_info_path, 'r') as file:
            for line in file:
                if "HG_Gain" in line: 
                    HGain_val = float((re.search(r'\d+\.\d+|\d+', line)).group())
                if "LG_Gain" in line: 
                    LGain_val = float((re.search(r'\d+\.\d+|\d+', line)).group())
                if "HV_Vbias[0]" in line:
                    bias = float((re.search(r'\s(-?\d*\.?\d+)', line)).group())
        """

# Define column names
if "999" in run_list:
    columns = [
        "TStamp_us",
        "Trg_Id",
        "Board_Id",
        "Num_Hits",
        "ChannelMask",
        "Ch_Id",
        "DataType",
        "PHA_LG",
        "PHA_HG",
        "Truth_en",
        "Peak_Sample"

    ]
else:
     columns = [
        "TStamp_us",
        "Trg_Id",
        "Board_Id",
        "Num_Hits",
        "ChannelMask",
        "Ch_Id",
        "DataType",
        "PHA_LG",
        "PHA_HG"

    ]   
count = 0
for pd_data in pd_data_list:
    label = label_list[count]
    count+=1
    # Create DataFrame
    df_run = pd.DataFrame(pd_data, columns=columns)

    #print(df_run.head())

    # Sum up LG and HG data per event basis, using the same Trg ID
    if "999" in run_list:
        # Implemented df_run[df_run["Truth_en"] == 0.662] select only events with a certain energy
        event_sum = df_run[df_run["Truth_en"] >= 0.00].groupby("Trg_Id")[["PHA_LG", "PHA_HG", "Peak_Sample","Truth_en"]].sum().reset_index()
        gain_mode = "Peak_Sample"
    else:
        event_sum = df_run.groupby("Trg_Id")[["PHA_LG", "PHA_HG"]].sum().reset_index()
        gain_mode = "PHA_HG"

    PHA_HG = event_sum[gain_mode]
    # Remove the noise 
    noise_cutoff = 1 #5300
    #PHA_HG = PHA_HG[PHA_HG > noise_cutoff]

    fig,ax = plt.subplots(1,2)
    x = np.arange(len(PHA_HG))

    counts, bin_edges = np.histogram(PHA_HG, bins='auto')
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    print(bin_centers)

    # Find peaks. To be tuned accordingly
    #peaks, properties = find_peaks(counts, height = np.max(counts) *0.2, distance = 1000)

    # Last detected peak should be the photopeak
    #photo_peak = peaks[-1]

    # DEBUGG STEP FOR NON CONVERGING FITS
    ax[0].hist(PHA_HG, bins = 20, alpha = 0.5, label = label)
    if "999" in run_list:
        energy_truth = event_sum["Truth_en"]
        ax[1].hist(energy_truth,bins = 'auto')
    #plt.plot(bin_centers[photo_peak], counts[photo_peak], 'rx', label='PhotoPeak')
    # Relative expected position of Compton Edge, relative to the detected PhotoPeak
    #plt.axvline(x=bin_centers[photo_peak] * (447 / 662), color='r', linestyle='--', label='Expected Compton Edge')
    """"
    if gain_mode == "PHA_HG":
        plt.title(f"Bias Voltage = {bias:.1f}V. HG = {HGain_val:.0f}")
    else:
        plt.title(f"Bias Voltage = {bias:.1f}. LG = {LGain_val:.0f}")
    """
    plt.xlabel("ADU")
    plt.ylabel("Counts")
    plt.legend()
    
plt.show()




"""
threshold_fraction = 0.3
peak_height = counts[photo_peak]
threshold = threshold_fraction * peak_height

start = photo_peak
end = photo_peak

while counts[start] > threshold:
    start-= 1

while counts[end] > threshold:
    end+=1

x_fit = bin_centers[start:end]
y_fit = counts[start:end]

p0 = [np.max(y_fit), bin_centers[photo_peak], 10000]

try:
    popt, pcov = curve_fit(gaussian, x_fit, y_fit, p0=p0)
    A, mu, sigma = popt
    fwhm = 2.355 * sigma
    energy_res = fwhm * 100 / mu
    print(f"Photopeak center = {mu:.2f}, FWHM = {fwhm:.2f}, Energy Resolution = {energy_res:.2f} perc.")
    fig, ax = plt.subplots()
    plt.plot(x_fit, gaussian(x_fit, *popt), label='Gaussian Fit', linestyle='--')
    plt.axvline(mu - fwhm/2, color='r', linestyle=':', label='FWHM')
    plt.axvline(mu + fwhm/2, color='r', linestyle=':')
    plt.plot(bin_centers, counts, label='PHA_HG', color = "blue", alpha = 0.2)
    plt.plot(bin_centers[photo_peak], counts[photo_peak], 'rx', label='PhotoPeak')

except Exception as e:
    print("Fit failed:", e)



fig, ax = plt.subplots()
plt.hist(PHA_HG, bins = 'auto', label = f"Energy Resolution = {energy_res:.2f} perc.")
plt.legend(title = "Energy spectrum NaI + Cs source 64 channel SiPM", title_fontsize = 24, fontsize = 24)

if gain_mode == "PHA_HG":
    plt.title(f"Bias Voltage = {bias:.1f}V. HG = {HGain_val:.0f}")
else:
    plt.title(f"Bias Voltage = {bias:.1f}. LG = {LGain_val:.0f}")
plt.xlabel("ADU")
plt.ylabel("Counts")
plt.show()
"""
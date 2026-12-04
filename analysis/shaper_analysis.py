import sys
import os
import uproot
import pandas as pd
import matplotlib.pyplot as plt

def shaper_analysis(run_number, iEvent):
    abs_path = f"/home/vlad/Documents/Simu/Geant4/KRANOS/Results/{run_number}/"
    
    # List of all files to open
    file_list = [
    f"{abs_path}/output0_t{t}.root"
    for t in range(6)
    if os.path.exists(f"{abs_path}/output0_t{t}.root")
]
    
    # Use uproot to open all files as a "chain"
    # This automatically chains all trees of the same name
    trigger_value = 10
    tree = uproot.concatenate(
        [f"{file}:SlowShaperForm" for file in file_list],
        library="pd"
    )
    single_event_tree = tree[tree["iEvent"] == iEvent]
    channel_grouping = single_event_tree.groupby(["cx", "cy"])
    for (cx, cy), channel_event_tree in channel_grouping:
        fig,ax = plt.subplots(1,2)
        ax_left = ax[0]
        ax_right = ax[1]
        hit_time_list = channel_event_tree["hitTime"].unique().tolist()
        for hit_time in hit_time_list:
            single_hitTime_tree = single_event_tree[single_event_tree["hitTime"] == hit_time]
            x_axis = single_hitTime_tree["samplingTime"]
            y_axis = single_hitTime_tree["shaperOut"]
            ax_left.plot(x_axis, y_axis, label = round(hit_time,2))
            #ax_righter.plot(x_axis, single_hitTime_tree["triggerSample"]) #Only works for FastShaper
        print("Number of detected photons: " + str(len(hit_time_list)))

        total_waveform = (
            channel_event_tree
            .groupby("samplingTime", as_index=False)
            .agg({"shaperOut": "sum"})
            .sort_values("samplingTime")
            )
        ax_right.plot(total_waveform["samplingTime"], total_waveform["shaperOut"], label = [cx,cy])
        ax_right.plot(total_waveform["samplingTime"], [trigger_value] * len(total_waveform["samplingTime"]), color = "red", linestyle = "-" )
        ax_right.text(
            total_waveform["samplingTime"].median(),
            trigger_value - 0.5,
            "Trigger value",
            color="red",
            ha="center",
            va="top",
            fontsize=10
        )
        ax_left.set_xlabel("Sampling Time")
        ax_left.set_ylabel("Amplitude")
        ax_left.legend()
        ax_left.set_title("Un-convoluted")
        ax_right.set_xlabel("Sampling Time")
        ax_right.set_ylabel("Amplitude")
        ax_right.legend()
        ax_right.set_title("Convoluted")
        '''
        if channel_event_tree["triggered"].iloc[0]:
            fig.suptitle("Ch. Triggered!")
        else:
            fig.suptitle("Ch. not Triggered!")
        '''
        plt.show()
        
    
    # Loop over rows and print
    '''
    for idx, row in single_event_tree.iterrows():
        print(
            f"eventID: {row['iEvent']} "
            f"hitID: {row['iHit']} "
            f"samplingTime: {row['samplingTime']} "
            f"shaperOutput: {row['shaperOut']} "
            f"hitTime: {row['hitTime']}"
        )
    '''

# If you want to run as a script with a command-line argument
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python shaper_analysis.py <run_number> iEvent")
        sys.exit(1)
    run_number = sys.argv[1]
    iEvent = int(sys.argv[2])
    shaper_analysis(run_number, iEvent)
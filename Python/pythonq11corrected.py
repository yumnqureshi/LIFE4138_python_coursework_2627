
#!/usr/bin/env python3

#corrected script below and translated script saved separetly as "plot_growth_translated.ipynb"

"""
Description of code function:
Analyses and compares growth in control and pesticide groups over a period of days. 
The code will read in and validate the input dataset.
It will calculate the mean length, sd, sample size and SEM for each group at each time point.
There will be a growth plot generated that will show growth lines, group means and error bars.

Suggested Improvements:
export summary stats into a csv file.

"""

#import libraries needed for data analysis, figures and calculations.
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

#input csv file and output figure
INPUT_CSV = "growth_data.csv"
OUTPUT_PNG = "growth_plot.png"

#needed for the chart legend and the order in which they are displayed.
GROUP_ORDER = ["Control", "Pesticide"]

#assigning a different colour to both groups for the chart.
COLOURS = {
    "Control": "tab:blue",
    "Pesticide": "tab:orange"
}

#setting the size and resolution for the figure
FIGURE_SIZE = (11, 7)
DPI = 300

#to display growth lines and setting transparency
SHOW_INDIVIDUALS = True
INDIVIDUAL_ALPHA = 0.15

#size of error bar ends
ERROR_BAR_CAPSIZE = 5

#making a fucntion to read in the csv file
def load_data(filename):
    df = pd.read_csv(filename)

    #the four columns needed for the analysis
    required_columns = {
        "group",
        "individual",
        "time",
        "length"
    }
    #checks for missing columns
    missing = required_columns - set(df.columns)

    #raises error if columns are missing
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )
    #converts the two columns tot numerical values
    df["time"] = pd.to_numeric(df["time"], errors="raise")
    df["length"] = pd.to_numeric(df["length"], errors="raise")

    #sorts the data according to the three columns.
    df = df.sort_values(
        ["group", "individual", "time"]
    )

    return df


#making a function to calculate summary stats
def calculate_summary(df):
    summary = (
        df.groupby(["group", "time"])
        .agg(
            #edited mean=("growth", "median") to mean=("length", "mean") as growth column is not present in the csv file and the code needs to calculate mean.
            mean=("length", "mean"),
            sd=("length", "std"),
            n=("length", "count")
        )
        .reset_index()
    )

    summary["sem"] = (
        #edited summary["sd"] / summary["n"] to include np.sqrt to correctly calculate SEM.
        summary["sd"] / np.sqrt(summary["n"])
        
    )

    return summary

#function to plot growth data and summary stats, includes figure size already defined above
def plot_growth(df, summary):
    fig, ax = plt.subplots(figsize=FIGURE_SIZE)

    #loops for each group, previoulsly defined in the begining of the script.
    for group in GROUP_ORDER:

        group_df = df[df["group"] == group]

        group_summary = summary[
            summary["group"] == group
        ].sort_values("time")

        #displays warning and skips the group if no data is available.
        if group_df.empty:
            print(f"Warning: No data for group '{group}'")
            continue

        colour = COLOURS.get(group, "grey")


        #plots growth lines if set to TRUE above
        if SHOW_INDIVIDUALS:

            for individual, individual_df in group_df.groupby(
                "individual"
            ):

                ax.plot(
                    individual_df["time"],
                    individual_df["length"],
                    color=colour,
                    alpha=INDIVIDUAL_ALPHA,
                    linewidth=1
                )


        #plots data and sets appearance for error bars and markers.
        ax.errorbar(
            group_summary["time"],
            group_summary["mean"],
            #changed error=group_summary["sem"] to yerr, as there is not valid "error" code. yerr is required as the sem is derived from length.
            yerr=group_summary["sem"],
            fmt="o-",
            color=colour,
            linewidth=2.5,
            markersize=5,
            capsize=ERROR_BAR_CAPSIZE,
            capthick=1.5,
            elinewidth=1.5,
            label=f"{group} (mean ± SEM)",
            zorder=10
        )


    #chaart title and font size
    ax.set_title(
        "Growth: Control vs Pesticide",
        fontsize=16
    )

    #axis labels, units, gridlines, legend and font sizes
    ax.set_xlabel("Time (days)", fontsize=13)
    ax.set_ylabel("Length (mm)", fontsize=13)

    ax.grid(True, alpha=0.25)

    ax.legend(fontsize=12)

    #ajusts the layout to make it neat and avoid any overlapping
    plt.tight_layout()

    #saves the figure 
    plt.savefig(
        OUTPUT_PNG,
        dpi=DPI,
        bbox_inches="tight"
    )

    #displays figure
    plt.show()

#main fuction the execute the whole analysis
def main(): 
    df = load_data(INPUT_CSV)

    print(f"Loaded {len(df)} measurements")

    print("\nGroups:")
    print(df["group"].value_counts())

    #calculates and prints sumary stats
    summary = calculate_summary(df)
    print("\nSummary statistics:")
    print(summary)

    #generates the plots
    plot_growth(df, summary)

    print(f"\nFigure saved to: {OUTPUT_PNG}")

#added main() to call all the fuctions above to run the script
main()
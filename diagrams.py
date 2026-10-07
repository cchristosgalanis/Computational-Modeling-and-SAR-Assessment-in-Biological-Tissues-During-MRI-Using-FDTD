import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

def plot_wave_snapshot(file_path):
    # read the data from the FDTD simulation
    df = pd.read_csv(file_path)
    
    # extract position (X) and Electric Field (E) arrays
    X = df['x'].values
    E = df['E'].values
    
    # setup the figure and axis
    fig, ax = plt.subplots(figsize=(10, 6))
    sns.set_theme(style="whitegrid")
    
    # plot the wave profile
    ax.plot(X, E, color='darkblue', linewidth=2, label='E(x)')
    
    # fill the area under the curve for better visual representation
    ax.fill_between(X, E, 0, color='blue', alpha=0.1)
    
    # add a horizontal zero-line for reference
    ax.axhline(0, color='black', linewidth=1, linestyle='--')
    
    # Titles and labels
    ax.set_title('FDTD 1D Wave Equation - Final Snapshot', fontsize=16, pad=15)
    ax.set_xlabel('Position (x)', fontsize=12)
    ax.set_ylabel('Electric Field Amplitude E(x)', fontsize=12)
    
    # add legend
    ax.legend(loc='upper right')
    
    # save and show the plot
    plt.tight_layout()
    plt.savefig("FDTD_1D_snapshot.png", dpi=300)
    plt.show()


if __name__ == "__main__":
    csv_file = "FDTD_wave_equation_results_100FourierTerms.csv"
    plot_wave_snapshot(csv_file)
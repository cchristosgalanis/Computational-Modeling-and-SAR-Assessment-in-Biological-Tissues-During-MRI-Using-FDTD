import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

def plot_wave_snapshot(file_path):
    # Ανάγνωση των δεδομένων FDTD από το CSV
    df = pd.read_csv(file_path)
    
    # Εξαγωγή των στηλών 
    X = df['x'].values
    E = df['E'].values
    H = df['H'].values
    
    # Αρχικοποίηση γραφήματος
    sns.set_theme(style="whitegrid")
    fig, ax1 = plt.subplots(figsize=(10, 6))
    
    # --- Άξονας 1: Ηλεκτρικό Πεδίο (E) ---
    color_e = 'darkblue'
    ax1.plot(X, E, color=color_e, linewidth=2, label='Electric Field (E)')
    ax1.fill_between(X, E, 0, color=color_e, alpha=0.1)
    ax1.set_xlabel('Position (x) [m]', fontsize=12)
    ax1.set_ylabel('Electric Field E (V/m)', color=color_e, fontsize=12)
    ax1.tick_params(axis='y', labelcolor=color_e)
    
    # Γραμμή αναφοράς (μηδέν)
    ax1.axhline(0, color='black', linewidth=1, linestyle='--')
    
    # --- Άξονας 2: Μαγνητικό Πεδίο (H) ---
    ax2 = ax1.twinx()  # Δημιουργία δεύτερου άξονα Y που μοιράζεται τον ίδιο άξονα X
    
    color_h = 'darkred'
    # Χρήση διακεκομμένης γραμμής για οπτικό διαχωρισμό
    ax2.plot(X, H, color=color_h, linewidth=2, linestyle='-.', label='Magnetic Field (H)')
    ax2.set_ylabel('Magnetic Field H (A/m)', color=color_h, fontsize=12)
    ax2.tick_params(axis='y', labelcolor=color_h)
    
    # Αφαίρεση του grid από τον δεύτερο άξονα για να μην επικαλύπτεται οπτικά με τον πρώτο
    ax2.grid(False)
    
    # --- Τίτλοι και Υπομνήματα ---
    plt.title('FDTD 1D Maxwell - Final Snapshot (E & H fields)', fontsize=16, pad=15)
    
    # Συνένωση των legends από τους δύο άξονες
    lines_1, labels_1 = ax1.get_legend_handles_labels()
    lines_2, labels_2 = ax2.get_legend_handles_labels()
    ax1.legend(lines_1 + lines_2, labels_1 + labels_2, loc='upper right')
    
    # Αποθήκευση και εμφάνιση
    plt.tight_layout()
    plt.savefig("FDTD_1DMaxwell_snapshot.png", dpi=300)
    plt.show()

if __name__ == "__main__":
    # Το όνομα αρχείου πρέπει να ταιριάζει ακριβώς με το output του C++ κώδικα
    csv_file = "FDTD_1DMaxwell.csv"
    plot_wave_snapshot(csv_file)
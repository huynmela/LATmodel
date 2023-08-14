import os
import matplotlib.pyplot as plt

def plot_avg_bonds(file_directory, save_path=None):
    # Get a list of all .txt files in the specified directory
    txt_files = [file for file in os.listdir(file_directory) if file.endswith('_avg_bonds.txt')]
    
    # Create a dictionary to store T_desired and avg_bond values
    data_dict = {}
    
    # Loop through each .txt file and extract data
    for txt_file in txt_files:
        # Extract the temperature value from the filename
        T_desired = float(txt_file.replace('_avg_bonds.txt', ''))
        
        # Read the average bond value from the file
        with open(os.path.join(file_directory, txt_file), 'r') as file:
            line = file.readline()
            parts = line.split()
            avg_bond = float(parts[1])  # Assuming the second part is avg_bond
            data_dict[T_desired] = avg_bond
    
    # Sort the dictionary items based on T_desired values
    sorted_data = sorted(data_dict.items())
    T_values, avg_bond_values = zip(*sorted_data)
    
    # Create the plot
    plt.figure(figsize=(10, 6))
    plt.plot(T_values, avg_bond_values, marker='o')
    plt.xlabel('T_desired')
    plt.ylabel('avg_bond')
    plt.title('T_desired vs. avg_bond')
    plt.grid(True)
    
    # Save the figure if a save_path is provided
    if save_path:
        plt.savefig(save_path)
    
    plt.show()

# Call the function and provide the directory where your _avg_bonds.txt files are located
# Also provide a save_path if you want to save the figure
plot_avg_bonds('/mnt/c/Users/mel/Desktop/LAT/data/results/2N_bond_test1/data/results', 'figure.png')

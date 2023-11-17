import csv
import os
import json
 
def read_csv_to_dict(filename):
    with open(filename, mode='r', newline='', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        return list(reader)
 
def join_csv_files(file1, file2, output_file, join_on):
    data1 = read_csv_to_dict(file1)
    data2 = read_csv_to_dict(file2)
    data2_dict = {(row[join_on[0]], row[join_on[1]]): row for row in data2}
 
    joined_data = []
    for row in data1:
        key = (row[join_on[0]], row[join_on[1]])
        if key in data2_dict:
            merged_row = {**row, **data2_dict[key]}
            joined_data.append(merged_row)
 
    if joined_data:
        with open(output_file, mode='w', newline='', encoding='utf-8') as file:
            writer = csv.DictWriter(file, fieldnames=joined_data[0].keys())
            writer.writeheader()
            for row in joined_data:
                writer.writerow(row)

def main():

    with open('config.json', 'r') as file:
        config = json.load(file)

    # Define the runs data
    runs = {
    'S5-0186-409': {
        'sample': [i for i in range(92, 96)],
        'donor_percentages': [47, 89, 10, 98, 99],
    },
    'S5-0007-579': {
        'sample': [i for i in range(80, 85)],
        'donor_percentages': [47, 89, 10, 98, 99],
    },
    'S5-0007-596': {
        'sample': [i for i in range(19, 27)],
        'donor_percentages': [95, 2, 2, 3.3, 1, 0, 0, 1.3],
    },
    'S5-0007-594': {
        'sample': [i for i in range(83, 91)],
        'donor_percentages': [93, 30, 80, 40, 100, 60, 98, 99],
    },
    }
 
    # Write to CSV
    with open(os.path.join(config['output_path'], 'chimerism_data.csv'), 'w', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=['Run', 'Sample', 'Expected Donor Chimerism'])
        writer.writeheader()
 
        for run_id, data in runs.items():
            for sample, donor_percentage in zip(data['sample'], data['donor_percentages']):
                writer.writerow({
                'Run': run_id,
                'Sample': sample,
                'Expected Donor Chimerism': f"{donor_percentage}%"
                })
 
    print("Initial CSV file created successfully.")

    # Join the files
    output = config['output_path']
    join_csv_files(os.path.join(output,'chimerism_data.csv'), os.path.join(output,'chimerism_percentages.csv'), os.path.join(output,'final_chimerism_data.csv'), ['Run', 'Sample'])
    print("Merged data written to 'final_chimerism_data.csv'")

if __name__ == "__main__":
    main()
import numpy as np

input_file = "zzz.txt"
output_file = "zzz_wei.txt"

col_index = 20

data_rows = []
with open(input_file, "r") as f:
    header = f.readline().strip()
    for line in f:
        header_identifier="lep1_pt"
        if line.strip().startswith(header_identifier):
            continue
        else:
            parts = line.strip().split()
            row = []
            for x in parts:
                row.append(x)
            Lum=9451
            cs=0.01591
            Ngen=28431.848876953125
            #value = float(parts[col_index])
            #new_quantity = (value*Lum*cs)/Ngen
            new_quantity = (Lum*cs)/Ngen
            row.append(new_quantity)
            data_rows.append(row)

with open(output_file, "w") as f:
    f.write(header + " weight\n")
    for row in data_rows:
        f.write(" ".join(map(str, row)) + "\n")


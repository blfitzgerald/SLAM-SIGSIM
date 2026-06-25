import os
from pathlib import Path
import sys
from datetime import datetime

# Usage: python script.py root_dir output_file startdate enddate
# Example: python script.py ./data output.txt 01012020 12312020

# Inputs
root_dir = Path(sys.argv[1])
output_file = sys.argv[2]
start_date_str = sys.argv[3]  # format: mmddyyyy
end_date_str = sys.argv[4]    # format: mmddyyyy

# Convert to datetime objects
start_date = datetime.strptime(start_date_str, "%m%d%Y")
end_date = datetime.strptime(end_date_str, "%m%d%Y")

files_per_line = 15
line_suffix = ",  $(SHAPEFILEDIR)$(HUC)/WS.shp, $(SHAPEFILEDIR)$(HUC)/WS.shx, $(SHAPEFILEDIR)$(HUC)/WS.dbf, $(SHAPEFILEDIR)$(HUC)/WS.prj, $(SHAPEFILEDIR)$(HUC)/WS.cpg, $(subCODELOC)$(PP2WAPCODE), $(subCODELOC)slam_functions.py, $(ENVLINK)"

# Collect all .nc files and filter based on date in filename
all_files = []
for p in root_dir.rglob("*.nc"):
    try:
        # Extract date from filename (assuming format like AORC.20210630.precip.nc)
        parts = p.name.split(".")
        for part in parts:
            if len(part) == 8 and part.isdigit():
                file_date = datetime.strptime(part, "%Y%m%d")
                if start_date <= file_date <= end_date:
                    all_files.append(str(p))
                break
    except Exception as e:
        print(f"Skipping {p}: {e}")

# Sort and write output
all_files = sorted(all_files)

with open(output_file, "w") as f:
    for i in range(0, len(all_files), files_per_line):
        line_files = all_files[i:i + files_per_line]
        line = ", ".join(line_files) + line_suffix + "\n"
        f.write(line)

print(f"Wrote {len(all_files)} file paths to '{output_file}' in lines of {files_per_line}.")

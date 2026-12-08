# main.py
"""
Run the structures sizing with the values from structure_inputs.py.

From the project folder:   python Structure/main.py   (or: python -m Structure.main)
Prints the summary and saves summary.txt, CSV files and plots.png in Structure/output/.
"""

import os
import sys

# lets you run this file directly (e.g. the VS Code Run button)
project_folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, project_folder)

import importlib

# the name of this folder ("Structure"), so the imports work whatever it is called
package = os.path.basename(os.path.dirname(os.path.abspath(__file__)))
run_structure = importlib.import_module(package + ".analysis").run_structure
Report = importlib.import_module(package + ".report").Report

result = run_structure()
report = Report(result, os.path.join(project_folder, package, "output"))
report.print_summary()
report.save()
print("Saved in " + report.output_folder)

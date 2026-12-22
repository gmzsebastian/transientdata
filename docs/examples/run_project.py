"""Run every stage of a project file from local tables."""

from transientdata import load_project, run_pipeline

# Settings
PROJECT_FILE = "tests/data/project.json"
OUTPUT_DIR = "project_output"

project = load_project(PROJECT_FILE, output_dir=OUTPUT_DIR)
final_table = run_pipeline(project)
print(f"The light curve is in {final_table}")

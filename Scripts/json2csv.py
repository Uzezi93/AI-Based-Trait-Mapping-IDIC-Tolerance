#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
import json
import argparse

# Function to flatten JSON
def flatten_json(data, prefix=''):
    flattened = {}
    for key, value in data.items():
        if isinstance(value, dict):
            flattened.update(flatten_json(value, prefix + key + '_'))
        else:
            flattened[prefix + key] = value
    return flattened

def main():
    # Argument parser
    parser = argparse.ArgumentParser(description="Convert JSON to CSV")
    parser.add_argument("-i", "--input", help="Path to the input JSON file", required=True)
    parser.add_argument("-o", "--output", help="Path to the output CSV file", required=True)
    args = parser.parse_args()

    # Set path to file
    p = Path(args.input)

    # Read JSON
    with p.open(mode='r', encoding='utf-8') as f:
        data = json.load(f)

    # Initialize an empty list to store flattened data
    flattened_data = []

    # Process each image's data
    for image_data in data.values():
        flattened_image_data = flatten_json(image_data)
        flattened_data.append(flattened_image_data)

    # Create DataFrame from flattened data
    df = pd.DataFrame(flattened_data)

    # Save to CSV
    csv_file = args.output
    df.to_csv(csv_file, index=False, encoding='utf-8')

if __name__ == "__main__":
    main()


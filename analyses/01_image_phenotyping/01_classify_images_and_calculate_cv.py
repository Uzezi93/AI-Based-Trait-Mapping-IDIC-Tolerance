import os
import argparse
import glob
import cv2
import traceback
from multiprocessing import Pool, cpu_count
from functools import partial
import numpy as np
import json
import csv
from plantcv import plantcv as pcv


# Ordinal class scores used only for the weighted sensitivity analysis.
# These scores rank symptom classes at equal intervals; they are not intended
# to represent physiologically calibrated differences among the classes.
#
# The normalized index follows the standard disease-severity-index structure:
# sum(class frequency * class score) / (maximum score * total frequency).
# See Chiang, Liu, and Bock (2017), Annals of Applied Biology 171:139-154.
# https://doi.org/10.1111/aab.12362
CHLOROSIS_CLASS_SCORES = {
    'Normal': 0,
    'MIDC': 1,
    'SIDC': 2,
    'VSIDC': 3,
}

# Define argument parser
def options():
    parser = argparse.ArgumentParser(description="Parallel Plant Imaging processing with PlantCV")
    parser.add_argument("-d", "--input_dir", help="Input directory containing image files.", required=True)
    parser.add_argument("-o", "--outdir", help="Output directory for classified images.", required=False, default="./classified-img")
    parser.add_argument("-r", "--result_dir", help="Result directory for result files.", required=False, default="./results")
    parser.add_argument("-m", "--mask_dir", help="Directory to save mask images.", required=False, default="./mask-images")
    parser.add_argument("-D", "--debug", help="Turn on debug, prints intermediate images.", action='store_true')
    args = parser.parse_args()
    return args

def extract_name(file_path):
    base = os.path.basename(file_path)
    return os.path.splitext(base)[0]

def process_image(image_file, outdir, result_dir, mask_dir, debug=False):
    result_data = {}
    try:
        # Clear previous outputs
        pcv.outputs.clear()

        # Read image
        img, imgpath, imgname = pcv.readimage(filename=image_file)
        
        # Use the output file from `plantcv-train.py` to run the multiclass naive bayes classification on the image.
        pdf_file = "naive_bayes_pdfs.txt"  # Adjust the path as necessary
        mask = pcv.naive_bayes_classifier(rgb_img=img, pdf_file=pdf_file)

        # Debug: Print unique values in each mask to check for non-zero values
        for label in ['Normal', 'MIDC', 'SIDC', 'VSIDC']:
            unique_values = np.unique(mask[label])
            print(f"Unique values in {label} mask: {unique_values}")
            white_pixel_count = np.sum(mask[label] == 255)
            total_pixel_count = mask[label].size
            print(f"Number of white pixels in {label} mask: {white_pixel_count} / {total_pixel_count} ({(white_pixel_count / total_pixel_count) * 100:.2f}%)")

        if debug:
            # Visualize masks if debug mode is enabled
            visualize_masks(img, mask)

        # Save each mask
        prefix = extract_name(image_file)
        for label in ['Normal', 'MIDC', 'SIDC', 'VSIDC']:
            # Create a binary mask (0s and 255s)
            binary_mask = np.where(mask[label] > 0, 255, 0).astype(np.uint8)
            mask_path = os.path.join(mask_dir, f'{label}_{prefix}.png')
            cv2.imwrite(mask_path, binary_mask)  # Save the binary mask image

        # Apply each mask to the original image to more accurately see what got masked
        Normal_img = pcv.apply_mask(mask=mask['Normal'], img=img, mask_color='black')
        MIDC_img = pcv.apply_mask(mask=mask['MIDC'], img=img, mask_color='black')
        SIDC_img = pcv.apply_mask(mask=mask['SIDC'], img=img, mask_color='black')
        VSIDC_img = pcv.apply_mask(mask=mask['VSIDC'], img=img, mask_color='black')

        # Optionally, save the classified image combining all masks
        classified_img = pcv.visualize.colorize_masks(masks=[mask['Normal'], mask['MIDC'], mask['SIDC'], mask['VSIDC']],
                                                      colors=['green', 'red', 'gold', 'white'])
        classified_img_path = os.path.join(outdir, f'{prefix}_classified.png')
        cv2.imwrite(classified_img_path, classified_img)

        # Add analysis results to the outputs
        pcv.outputs.add_observation(sample=prefix, variable='image_name', trait='Image Name', method='filename', scale='none', datatype=str, value=imgname, label='none')
        # Count pixels assigned to each canopy class. Background pixels are
        # excluded because they are absent from all four class masks.
        class_pixel_counts = {
            label: int(np.count_nonzero(mask[label]))
            for label in CHLOROSIS_CLASS_SCORES
        }
        classified_canopy_pixels = sum(class_pixel_counts.values())

        if classified_canopy_pixels == 0:
            raise ValueError(
                f"No canopy pixels were classified for {prefix}; scores cannot be calculated."
            )

        normal_pixels = class_pixel_counts['Normal']
        midc_pixels = class_pixel_counts['MIDC']
        sidc_pixels = class_pixel_counts['SIDC']
        vsidc_pixels = class_pixel_counts['VSIDC']
        chlorotic_pixels = midc_pixels + sidc_pixels + vsidc_pixels

        # Class-specific canopy proportions (0-1).
        percent_MIDC = midc_pixels / classified_canopy_pixels
        percent_SIDC = sidc_pixels / classified_canopy_pixels
        percent_VSIDC = vsidc_pixels / classified_canopy_pixels
        percent_Normal = normal_pixels / classified_canopy_pixels

        # Primary phenotype: the fraction of classified canopy pixels showing
        # any chlorosis, without distinguishing symptom intensity.
        chlorotic_canopy_proportion = chlorotic_pixels / classified_canopy_pixels

        # Sensitivity phenotype: an ordinally weighted severity index.
        # Normal, MIDC, SIDC, and VSIDC receive scores of 0, 1, 2, and 3.
        # Dividing by the maximum score (3) keeps the index on a 0-1 scale.
        weighted_cv_score = (
            CHLOROSIS_CLASS_SCORES['MIDC'] * midc_pixels
            + CHLOROSIS_CLASS_SCORES['SIDC'] * sidc_pixels
            + CHLOROSIS_CLASS_SCORES['VSIDC'] * vsidc_pixels
        ) / (
            CHLOROSIS_CLASS_SCORES['VSIDC'] * classified_canopy_pixels
        )

        # Create measurements
        measurements = {
            'percent_MIDC': {
                'trait': 'percent of plant with moderate IDC',
                'value': percent_MIDC
            },
            'percent_SIDC': {
                'trait': 'percent of plant with severe IDC',
                'value': percent_SIDC
            },
            'percent_VSIDC': {
                'trait': 'percent of plant with very severe IDC',
                'value': percent_VSIDC
            },
            'percent_Normal': {
                'trait': 'percent of plant with no IDC',
                'value': percent_Normal
            },
            'percent_chlorotic': {
                # Retained as a legacy alias so existing downstream scripts do
                # not break. Use chlorotic_canopy_proportion in new analyses.
                'trait': 'chlorotic canopy proportion (legacy variable name)',
                'value': chlorotic_canopy_proportion
            },
            'chlorotic_canopy_proportion': {
                'trait': 'proportion of classified canopy showing any chlorosis',
                'value': chlorotic_canopy_proportion
            },
            'weighted_cv_score': {
                'trait': 'ordinally weighted chlorosis severity score',
                'value': weighted_cv_score
            }
        }

        # Add observations to PlantCV outputs
        for var_name, var_info in measurements.items():
            pcv.outputs.add_observation(
                sample=prefix,
                variable=var_name,
                trait=var_info['trait'],
                method=(
                    'ordinal severity index (0,1,2,3), normalized by maximum score'
                    if var_name == 'weighted_cv_score'
                    else 'ratio of classified canopy pixels'
                ),
                scale='proportion (0-1)',
                datatype=float,
                value=var_info['value'],
                label='proportion'
            )

        # Print measurements
        print("Percent of plant with moderate IDC:", pcv.outputs.observations[prefix]['percent_MIDC']['value'])
        print("Percent of plant with severe IDC:", pcv.outputs.observations[prefix]['percent_SIDC']['value'])
        print("Percent of plant with very severe IDC:", pcv.outputs.observations[prefix]['percent_VSIDC']['value'])
        print("Percent of plant with no IDC:", pcv.outputs.observations[prefix]['percent_Normal']['value'])
        print("Chlorotic canopy proportion:", pcv.outputs.observations[prefix]['chlorotic_canopy_proportion']['value'])
        print("Weighted CV score:", pcv.outputs.observations[prefix]['weighted_cv_score']['value'])

        # Save results to be combined later
        result_data[prefix] = pcv.outputs.observations[prefix]

        # Optionally print debug information
        if debug:
            print(f'Processed {image_file}')
            # Print classified_img details for debugging
            print(f'classified_img type: {type(classified_img)}, shape: {classified_img.shape}')
    
    except Exception as e:
        print(f'Error processing {image_file}: {str(e)}')
        traceback.print_exc()  # Use traceback to print exception details
    
    return result_data


def get_observation_value(sample_observations, variable):
    """Return a scalar value from a PlantCV observation record."""
    value = sample_observations[variable]['value']
    if isinstance(value, (list, tuple)):
        if len(value) != 1:
            raise ValueError(
                f"Expected one value for {variable}, but found {len(value)} values."
            )
        value = value[0]
    return float(value)


def save_sensitivity_analysis(combined_results, result_dir):
    """Save paired scores and their across-image Pearson correlation."""
    score_rows = []
    for sample, observations in combined_results.items():
        if (
            'chlorotic_canopy_proportion' not in observations
            or 'weighted_cv_score' not in observations
        ):
            continue

        score_rows.append({
            'image_name': sample,
            'chlorotic_canopy_proportion': get_observation_value(
                observations, 'chlorotic_canopy_proportion'
            ),
            'weighted_cv_score': get_observation_value(
                observations, 'weighted_cv_score'
            ),
        })

    score_file = os.path.join(result_dir, 'chlorosis_score_sensitivity_analysis.csv')
    with open(score_file, 'w', newline='') as outfile:
        writer = csv.DictWriter(
            outfile,
            fieldnames=[
                'image_name',
                'chlorotic_canopy_proportion',
                'weighted_cv_score',
            ],
        )
        writer.writeheader()
        writer.writerows(score_rows)

    summary = {
        'n_images': len(score_rows),
        'pearson_r': None,
        'primary_score': 'chlorotic_canopy_proportion',
        'sensitivity_score': 'weighted_cv_score',
        'weights': CHLOROSIS_CLASS_SCORES,
        'reference': (
            'Chiang KS, Liu HI, Bock CH. 2017. A discussion on disease '
            'severity index values. Part I. Annals of Applied Biology '
            '171:139-154. https://doi.org/10.1111/aab.12362'
        ),
    }

    if len(score_rows) >= 2:
        unweighted = np.asarray(
            [row['chlorotic_canopy_proportion'] for row in score_rows],
            dtype=float,
        )
        weighted = np.asarray(
            [row['weighted_cv_score'] for row in score_rows],
            dtype=float,
        )
        if np.std(unweighted) > 0 and np.std(weighted) > 0:
            summary['pearson_r'] = float(np.corrcoef(unweighted, weighted)[0, 1])

    summary_file = os.path.join(result_dir, 'chlorosis_score_sensitivity_summary.json')
    with open(summary_file, 'w') as outfile:
        json.dump(summary, outfile, indent=4)

    print(f"Sensitivity-analysis scores saved to {score_file}")
    if summary['pearson_r'] is None:
        print("Pearson correlation could not be calculated (insufficient or invariant scores).")
    else:
        print(
            "Pearson correlation between unweighted and weighted scores: "
            f"r = {summary['pearson_r']:.4f} (n = {summary['n_images']})"
        )

def main():
    args = options()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(args.result_dir, exist_ok=True)
    os.makedirs(args.mask_dir, exist_ok=True)

    # List all image files in the input directory
    image_files = glob.glob(os.path.join(args.input_dir, '*.JPG'))  # Adjust the file extension as per your images

    # Print the number of images found
    print(f'Found {len(image_files)} images in {args.input_dir}')

    if not image_files:
        print(f'No images found in {args.input_dir}. Exiting.')
        return

    # Configure multiprocessing pool
    num_processes = min(cpu_count(), len(image_files))
    print(f'Processing {len(image_files)} images with {num_processes} processes.')

    # Initialize multiprocessing pool
    with Pool(processes=num_processes) as pool:
        # Use partial to fix arguments for process_image function
        process_func = partial(process_image, outdir=args.outdir, result_dir=args.result_dir, mask_dir=args.mask_dir, debug=args.debug)
        # Map image processing function to each image file in parallel
        results = pool.map(process_func, image_files)

    # Combine results from all processes
    combined_results = {}
    for result in results:
        if result:
            combined_results.update(result)

    # Save the combined results to a single JSON file
    combined_result_file = os.path.join(args.result_dir, 'combined_results.json')
    with open(combined_result_file, 'w') as outfile:
        json.dump(combined_results, outfile, indent=4)

    # Save a simple table and summary for the reviewer-requested sensitivity analysis.
    save_sensitivity_analysis(combined_results, args.result_dir)

    print("All images processed and results saved to combined_results.json.")

if __name__ == '__main__':
    main()

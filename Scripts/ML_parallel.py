import os
import argparse
import glob
import cv2
import traceback
from multiprocessing import Pool, cpu_count
from functools import partial
import numpy as np
import json
from plantcv import plantcv as pcv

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
        total_chlorosis = np.count_nonzero(mask['MIDC']) + np.count_nonzero(mask['SIDC']) + np.count_nonzero(mask['VSIDC'])
        Normal = np.count_nonzero(mask['Normal'])
        percent_MIDC = np.count_nonzero(mask['MIDC']) / (total_chlorosis + Normal)
        percent_SIDC = np.count_nonzero(mask['SIDC']) / (total_chlorosis + Normal)
        percent_VSIDC = np.count_nonzero(mask['VSIDC']) / (total_chlorosis + Normal)
        percent_Normal = Normal / (total_chlorosis + Normal)
        total_percent_chlorotic = total_chlorosis / (total_chlorosis + Normal)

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
                'trait': 'total percent of plant with chlorosis',
                'value': total_percent_chlorotic
            }
        }

        # Add observations to PlantCV outputs
        for var_name, var_info in measurements.items():
            pcv.outputs.add_observation(
                sample=prefix,
                variable=var_name,
                trait=var_info['trait'],
                method='ratio of pixels',
                scale='percent',
                datatype=float,
                value=var_info['value'],
                label='percent'
            )

        # Print measurements
        print("Percent of plant with moderate IDC:", pcv.outputs.observations[prefix]['percent_MIDC']['value'])
        print("Percent of plant with severe IDC:", pcv.outputs.observations[prefix]['percent_SIDC']['value'])
        print("Percent of plant with very severe IDC:", pcv.outputs.observations[prefix]['percent_VSIDC']['value'])
        print("Percent of plant with no IDC:", pcv.outputs.observations[prefix]['percent_Normal']['value'])
        print("Total percent of plant with chlorosis:", pcv.outputs.observations[prefix]['percent_chlorotic']['value'])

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

    print("All images processed and results saved to combined_results.json.")

if __name__ == '__main__':
    main()

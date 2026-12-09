import matplotlib.pyplot as plt

import im_filtering.bad_pixel_calibration as bp
import im_filtering.non_uniformity_calibration as nuc
import im_filtering.morph_filter_ellipse as morph
from im_filtering.helper_functions.file_io import *



def combined_filtering(image: np.ndarray, dark: np.ndarray) -> np.ndarray:

    nuc_corr = nuc.apply_calibration(image)
    dark_sub = nuc_corr - nuc.apply_calibration(dark)
    bp_corr = bp.bp_correction(dark_sub)
    morph_filtered = morph.morph_filter_image_ellipse(bp_corr)

    return(morph_filtered)

def find_dark(folder_path: str) -> str:

    # check for dark file in existing folder
    [path_input, file_names, _] = check_folder(folder_path, "fits")
    dark_path = ""
    for file_name in file_names:
        if "dark" in file_name:
            dark_path = os.path.join(path_input, file_name)
            break

    # if not found, ask user
    if dark_path == "":
        file_names, path_input = get_directory_input(message="Input path to dark frame .fits file: ")
        dark_path = os.path.join(path_input, file_names[0])

    return(dark_path)

def main():

    file_names, path_input = get_directory_input()
    file_path = os.path.join(path_input, file_names[0])

    [folder_path, file_names, _] = check_folder(path_input, "fits")
    dark_path = find_dark(folder_path)

    dark = read_fits_file(dark_path)
    image = read_fits_file(file_path)

    filtered_image = combined_filtering(image, dark)

    plt.figure()
    plt.imshow(image, vmax = 5000)
    plt.title("Original Image")

    plt.figure()
    plt.imshow(filtered_image, vmax = 2500)
    plt.title("Filtered Image")
    plt.colorbar
    plt.show()    

    filtered_file_path = file_path.split(".")[0] + "_filtered.fits"
    write_fits_file(filtered_image, filtered_file_path)

if __name__ == "__main__":
    main()
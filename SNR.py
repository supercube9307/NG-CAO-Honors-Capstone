import numpy as np
import matplotlib.pyplot as plt

from im_filtering.helper_functions.file_io import *
import im_filtering.morph_filter_ellipse as morph
from combined_filter import combined_filtering
from combined_filter import find_dark

KERNEL_SIZE = 20 # double check with original paper

def get_subframe(data: np.ndarray, y:int, x:int) -> np.ndarray:

    y_slice = slice(int(y - KERNEL_SIZE // 2), int(y - KERNEL_SIZE // 2 + KERNEL_SIZE))
    x_slice = slice(int(x - KERNEL_SIZE // 2), int(x - KERNEL_SIZE // 2 + KERNEL_SIZE))

    subframe = data[y_slice , x_slice]

    return subframe

def set_subframe(data: np.ndarray, y:int, x:int, subframe):

    y_slice = slice(int(y - KERNEL_SIZE // 2), int(y - KERNEL_SIZE // 2 + KERNEL_SIZE))
    x_slice = slice(int(x - KERNEL_SIZE // 2), int(x - KERNEL_SIZE // 2 + KERNEL_SIZE))

    data[y_slice , x_slice] = subframe

def find_PSFs(frame, psf_count):

    # make copy to erase psfs already chosen without destroying original data
    new_frame = frame.copy()
    # ignore PSFs too close to edge
    frame_padded = new_frame[KERNEL_SIZE//2:-KERNEL_SIZE//2,KERNEL_SIZE//2:-KERNEL_SIZE//2]

    psf_locs = []
    for idx in range(0, psf_count):
        psf_loc = np.argwhere(frame_padded == np.max(frame_padded))[0]
        psf_loc = [i + KERNEL_SIZE // 2 for i in psf_loc] # unpad the PSF Location
        psf_locs.append(psf_loc)

        psf_y = psf_loc[0]; psf_x = psf_loc[1]        

        y_slice = slice(int(psf_y - KERNEL_SIZE // 2), int(psf_y - KERNEL_SIZE // 2 + KERNEL_SIZE))
        x_slice = slice(int(psf_x - KERNEL_SIZE // 2), int(psf_x - KERNEL_SIZE // 2 + KERNEL_SIZE))

        new_frame[y_slice , x_slice] = np.zeros([KERNEL_SIZE, KERNEL_SIZE])

    # plt.figure()

    # plt.subplot(1,2,1)
    # plt.imshow(frame, vmax = 10000)
    # plt.title('Original Frame')

    # plt.subplot(1,2,2)
    # plt.imshow(new_frame, vmax = 10000)
    # plt.title('PSFs Identified')

    # plt.show()

    return(psf_locs)

def get_SNR(frame, psf_loc):
        
    psf_y = psf_loc[0]; psf_x = psf_loc[1]

    psf_subframe = get_subframe(frame, psf_y, psf_x)
    snr = np.max(psf_subframe) / np.median(psf_subframe)

    return(snr, psf_subframe)

def show_PSFs_grid(subframes, title, vmax = 10000.0):

    psf_count = len(subframes)
    root = int(np.sqrt(psf_count))
    for i in range(root, 0, -1):
        if psf_count % i == 0:
            y_size, x_size = i, psf_count // i
            break

    plt.figure()
    for i in range(0, psf_count):
        plt.subplot(y_size, x_size, i + 1)
        plt.imshow(subframes[i], vmax = vmax)

    plt.suptitle(title)

    # plt.show()

def main():

    psf_count = 20

    file_names, path_input = get_directory_input()
    file_path = os.path.join(path_input, file_names[0])

    raw_data  = read_fits_file(file_path)
    dark_path = find_dark(path_input)
    dark_frame = read_fits_file(dark_path)
    
    flt_data = combined_filtering(raw_data, dark_frame)
    psf_locs = find_PSFs(flt_data, psf_count)

    raw_SNRs = []
    flt_SNRs = []
    raw_PSF_subframes = []
    flt_PSF_subframes = []
    for psf_loc in psf_locs:

        [raw_SNR, raw_subframe] = get_SNR(raw_data, psf_loc)
        [flt_SNR, flt_subframe] = get_SNR(flt_data, psf_loc)

        raw_PSF_subframes.append(raw_subframe)
        flt_PSF_subframes.append(flt_subframe)
        raw_SNRs.append(raw_SNR)
        flt_SNRs.append(flt_SNR)

    strel_subframes = []
    pars_list, n_rows, n_cols = morph.get_pars_list()
    for idx in range(0, n_rows*n_cols):
        ellipse = morph.ellipse_from_parameters(pars_list[idx])
        strel_subframes.append(ellipse)

    show_PSFs_grid(raw_PSF_subframes, 'Raw PSFs')
    show_PSFs_grid(flt_PSF_subframes, 'Filtered PSFs')
    show_PSFs_grid(strel_subframes, 'Structure Elements', vmax = 0.5)

    diff_SNRs = np.subtract(flt_SNRs, raw_SNRs)

    print(np.array(flt_SNRs).astype(float).tolist())

    plt.figure()

    plt.subplot(3,1,1)
    plt.bar(range(0, psf_count), raw_SNRs)
    plt.title('Raw SNRs')

    plt.subplot(3,1,2)
    plt.bar(range(0, psf_count), flt_SNRs)
    plt.title('Filtered SNRs')

    plt.subplot(3,1,3)
    plt.bar(range(0, psf_count), diff_SNRs)
    plt.title('SNR Difference')

    plt.show()

if __name__ == "__main__":
    main()
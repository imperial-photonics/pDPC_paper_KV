import re
import sys
from functools import reduce
from math import ceil
from typing import Callable

from scipy.ndimage import affine_transform
from skimage.transform import warp

from collect_posLabels import getFOVs, getFOVmode

from pDPC_20250331 import *


# %% read/write imagej tif
def read_imagej_tif(
    img_path: str | os.PathLike | pathlib.Path,
    tolerant_mode: bool = False,
) -> tuple[np.ndarray, tuple | None]:
    """
    Read imagej tif file

    Args:
        img_path: path to imagej tif file
        tolerant_mode: if True, will try to read data as np.ndarray even if
            imagej metadata is missing or inconsistent with data read in

    Returns:
        data (TZCYX(S)) as np.ndarray, (TZYX resolution value list, TZYX resolution unit list)

    """
    img_path = pathlib.Path(img_path)

    if img_path.exists() and img_path.suffix in [".tiff", ".tif", ".ome.tif"]:
        with tiff.TiffFile(img_path) as tif:
            # read data as np.ndarray
            try:
                data = tif.asarray()
            except:
                try:
                    data = np.stack([page.asarray() for page in tif.pages], axis=0)
                except:
                    raise IOError("Failed to read image data as np.ndarray")

            # read imagej metadata
            ij_tags = dict([(t.name, t.value) for t in tif.pages[0].tags])
            ij_mtdt = (
                tif.imagej_metadata
                if tif.imagej_metadata is not None
                else (
                    dict(re.findall(r"(.*)=(.*)\n", ij_tags["ImageDescription"]))
                    if "ImageDescription" in ij_tags.keys()
                    else None
                )
            )
            # print(ij_mtdt)
            # print(tif.pages[0].tags)

            if ij_tags and ij_mtdt is not None:
                # determine proper data shape
                data_shape_tzc = []
                for i, key in enumerate(["frames", "slices", "channels"]):
                    if key in ij_mtdt.keys():
                        data_shape_tzc.append(ij_mtdt[key])
                    else:
                        data_shape_tzc.append(1)
                # print(data_shape_tzc)

                # reshape data to the expected shape if needed
                Yax_ind = (
                    -3
                    if "SamplesPerPixel" in ij_tags.keys()
                    and ij_tags["SamplesPerPixel"] > 1
                    else -2
                )
                if data_shape_tzc != list(data.shape[:Yax_ind]):
                    # need reshape
                    if np.prod(data_shape_tzc) == np.prod(data.shape[:Yax_ind]):
                        new_shape = data_shape_tzc + list(data.shape[Yax_ind:])
                        data = np.reshape(data, newshape=new_shape, order="C")
                        print(
                            f"Reshape data w. newshape={data.shape:} to match expected TZC shape {data_shape_tzc:}."
                            + ("" if Yax_ind == -2 else " (S)")
                        )
                    else:
                        if tolerant_mode:
                            print(
                                f"Cannot reshape data w. shape={data.shape:} to match expected TZC shape {data_shape_tzc:}."
                                + ("" if Yax_ind == -2 else " (S)")
                            )
                            print("Will return image data as-is")
                        else:
                            raise ValueError(
                                f"Cannot reshape data w. shape={data.shape:} to match expected TZC shape {data_shape_tzc:}."
                                + ("" if Yax_ind == -2 else " (S)")
                            )

                # determine TZYX resolution
                res_per_unit = [
                    (ij_mtdt[key] if key in ij_mtdt.keys() else (0 if i == 0 else 1))
                    if i < 2
                    else (
                        (ij_tags.get(key)[1] / ij_tags.get(key)[0])
                        if key in ij_tags.keys()
                        else 1
                    )
                    for i, key in enumerate(
                        ["finterval", "spacing", "YResolution", "XResolution"]
                    )
                ]
                res_unit = [
                    ij_mtdt[key]
                    if key in ij_mtdt.keys()
                    else ("sec" if i == 0 else tiff.TIFF.RESUNIT.NONE)  # "-"
                    for i, key in enumerate(["tunit", "zunit", "yunit", "unit"])
                ]

                return data, (res_per_unit, res_unit)
            else:
                if tolerant_mode:
                    print("No metadata found - will just return image data as-is")
                    return data, None
                else:
                    raise ValueError("No metadata found")
    else:
        raise ValueError(f"Invalid image path: {img_path:}")


def write_imagej_tif(
    sv_path: str | os.PathLike | pathlib.Path,
    data: np.ndarray,
    res_info: tuple[list, list] | None = None,
    description: str = "",
    **kwargs,
):
    """
    Write imagej tif file

    Args:
        sv_path: path to save imagej tif file
        data: image data as np.ndarray, TZCYX(S)
        res_info: (TZYX resolution value list, TZYX resolution unit list)
        description: imagej description (show Info...)
    Returns:

    """
    sv_path = pathlib.Path(sv_path)
    if sv_path.suffix not in [".tiff", ".tif", ".ome.tif"]:
        raise ValueError(f"Invalid save path: {sv_path:}")
    if data.size <= 0 or data.ndim > 6 or data.ndim <= 0:
        raise ValueError(
            f"Cannot save array w. ndim={data.ndim:} (>6 or <=0) as ImageJ Hyperstack"
        )

    if not sv_path.parent.exists():
        print(f"Created directories: {sv_path:}")
        os.makedirs(os.path.dirname(sv_path))

    if data.ndim < 2:
        data = np.expand_dims(data, axis=np.arange(2 - data.ndim))
    if data.ndim == 6:
        if data.dtype not in [np.uint8, np.float32]:
            data = data.astype(np.float32)
    else:
        if data.dtype not in [np.uint8, np.uint16, np.float32]:
            data = data.astype(np.float32)

    ij_mtdt = {"Info": description + ("\n" if description else ""), **kwargs}
    res_keys = ["finterval", "spacing", "YResolution", "XResolution"]
    unit_keys = ["tunit", "zunit", "yunit", "unit"]
    if res_info is not None:
        for res_key, unit_key, res, res_unit in zip(
            res_keys, unit_keys, res_info[0], res_info[1]
        ):
            ij_mtdt[res_key] = res
            if res_unit is not tiff.TIFF.RESUNIT.NONE:
                ij_mtdt[unit_key] = res_unit

    with tiff.TiffWriter(
        sv_path,
        imagej=True,
    ) as tif:
        tif.write(
            data=data,
            metadata=ij_mtdt,
            resolution=tuple(1 / res for res in res_info[0][-2:][::-1])
            if res_info
            else None,
        )


# %% read MM2 MDA raw data
def read_MM2_MDA_separate(
    raw_dir: str | os.PathLike | pathlib.Path, subDir_name: str
) -> tuple[list[np.ndarray], list[str]]:
    """
    - Read MM2 MDA raw data (saved in separate mode) from "raw_dir/subDir_name/" folder,
    - NOT compatible with skipFrame raw data (saved in separate mode) - will automatically fill in skipped frames with 0

    Args:
        raw_dir: path to raw data saved folder
        subDir_name: subDir_name where this FOV in MM2 is saved

    Returns: imgs, ChNames: tuple[np.ndarray, list[str]], imgs in TZCYX sequence

    """
    raw_dir = pathlib.Path(raw_dir)
    subDir_path = raw_dir.joinpath(subDir_name)

    assert raw_dir.exists() and raw_dir.is_dir(), f"Invalid raw_dir: {raw_dir:}"
    assert subDir_path.exists() and subDir_path.is_dir(), (
        f"Invalid subDir_path: {subDir_path:}"
    )

    with open(os.path.join(subDir_path, "metadata.txt")) as f:
        metadata = json.loads(f.read()).get("Summary")
        ChNames = metadata.get("ChNames")

    with tiff.TiffSequence(
        os.path.join(subDir_path, "img*.tif"),
        pattern=r"_channel(\d+)_position(\d+)_time(\d+)_z(\d+)",
    ) as tif:
        # automatically read in as CPTZYX(S), need TZCYX(S)
        imgs = np.moveaxis(tif.asarray(), 0, 3).squeeze(axis=0)

    # convert imgs to list, every element corr. to one channel
    imgs = [imgs[:, :, [i], ...] for i in range(imgs.shape[2])]

    return imgs, ChNames


def read_MM2_MDA_stack(
    raw_dir: str | os.PathLike | pathlib.Path,
    filenames: list[str],
    verbose: bool = False,
) -> tuple[list[np.ndarray], list[str]]:
    """
    - Read MM2 MDA raw data at one position/FOV which has been saved as MMStack files.
    - Compatible with skipFrame raw data & RGB raw data
    - Raise ValueError if failed to read micromanager metadata from any raw data files.

    Args:
        raw_dir: path to the directory where all raw data are saved
        filenames: names of all raw data files related to this position/FOV
        verbose: print info for checking & debugging

    Return:
        imgs_cs: raw images in TZCYX order. Every element corr. to one channel.
        ChNames: channel names corr. to imgs_cs.
    """
    raw_dir = pathlib.Path(raw_dir)
    assert raw_dir.exists() and raw_dir.is_dir(), f"Invalid raw_dir: {raw_dir:}"

    for i, filename in enumerate(filenames):
        with tiff.TiffFile(os.path.join(raw_dir, filename)) as tif:
            if not tif.micromanager_metadata:
                raise ValueError("Failed to read micromanager metadata.")

            mm_mtdt = tif.micromanager_metadata["Summary"]

            if i == 0:
                imgs, cs, ss, fs = [], [], [], []
                w, h, ChNames = tuple(
                    mm_mtdt.get(key) for key in ["Width", "Height", "ChNames"]
                )
                frame_num, channel_num, slice_num = 1, 1, 1
                for k, v in mm_mtdt["IntendedDimensions"].items():
                    match k[0]:
                        case "t":
                            frame_num = v
                        case "z":
                            slice_num = v
                        case "c":
                            channel_num = v
                if verbose:
                    print(frame_num, slice_num, channel_num, h, w, ChNames)

            indexMap = tif.micromanager_metadata["IndexMap"]
            try:
                c, s, f = tuple(
                    indexMap.get(key) for key in ["Channel", "Slice", "Frame"]
                )
            except:
                # check axis order
                for j, k in enumerate(mm_mtdt["AxisOrder"]):
                    match k[0]:
                        case "t":
                            f = indexMap[:, j].tolist()
                        case "z":
                            s = indexMap[:, j].tolist()
                        case "c":
                            c = indexMap[:, j].tolist()
                        case "p":
                            pass

            imgs += [page.asarray() for page in tif.pages]
            cs += c
            ss += s
            fs += f

    # reorder to TZCYX(S)
    imgs, cs, ss, fs = tuple(
        np.asarray(v)
        for v in zip(*sorted(zip(imgs, cs, ss, fs), key=lambda e: (e[3], e[2], e[1])))
    )
    imgs_cs = [imgs[cs == i] for i in range(channel_num)]
    newshape = tuple([-1, slice_num, 1] + list(imgs_cs[0].shape[1:]))
    imgs_cs = [np.reshape(img, newshape=newshape) for img in imgs_cs]
    if verbose:
        print([img.shape for img in imgs_cs])
    return imgs_cs, ChNames


# %% utility
class MDA_save_mode(IntEnum):
    """
    IntEnum class for MDA save mode
    """

    RAW_STACK = 0
    RAW_SEPARATE = 1


def chunk_3dImgs(ary: np.ndarray, chunk_num: int) -> list[np.ndarray]:
    """
    split 3d input array along the first axis into small stacks w. total num = chunk_num

    Args:
        ary: input array, MUST be 3d - otherwise an Error will be raise
        chunk_num: numbe of small stacks the input array is split into

    Returns:
        ary_chunks: a list of small stacks split in order

    """
    assert ary.ndim == 3
    chunk_indices = np.arange(chunk_num) * (ary.shape[0] // chunk_num)
    chunk_indices = chunk_indices[(chunk_indices > 0) * (chunk_indices < ary.shape[0])]
    ary_chunks = np.split(ary, chunk_indices, axis=0)
    return ary_chunks


def chunk_process(
    img: np.ndarray, chunk_num: int, proc_func: Callable[..., np.ndarray], **kwargs
):
    """
    process input array in chunks
    Args:
        img: input array, at least 2d
        chunk_num: number of chunks to split the input array
        proc_func: function to process the input array,
            MUST return an array with the same shape as input except the last two axes
        **kwargs: keyword arguments for proc_func

    Returns:
        img_proc: processed array, same shape as input except the last two axes
    """
    assert img.ndim >= 2, f"img.ndim {img.ndim} < 2."
    assert chunk_num >= 0, f"chunk_num {chunk_num} <  0."
    assert callable(proc_func), f"proc_func {proc_func} is not callable."

    oldshape, h, w = img.shape[:-2], img.shape[-2], img.shape[-1]
    img_3d = np.reshape(img, newshape=(-1, h, w))
    img_proc_3d = np.concatenate(
        [
            proc_func(img_chunk, **kwargs)
            for img_chunk in (
                chunk_3dImgs(img_3d, chunk_num) if chunk_num > 0 else img_3d
            )
        ],
        axis=0,
    )
    newshape = oldshape + img_proc_3d.shape[-2:]
    img_proc = np.reshape(img_proc_3d, newshape=newshape)
    return img_proc


# %% MDA raw split channels and save
def split_MDA_Raw(
    raw_dir: str | os.PathLike | pathlib.Path,
    MDA_mode: MDA_save_mode,
    posLabel: str,
) -> list[str]:
    """
    This function split MDA raw data into channels and save them in data_analysis/ChName/posLabel.tif

    Args:
        raw_dir: path to the directory where all raw data are saved
        MDA_mode: MDA save mode, see MDA_save_mode
        posLabel: posLabel to process, normally obtained by running collect_posLabels.py

    Returns:
        ChNames: channel names of the saved images
    """
    t0 = time()

    # check inputs
    raw_dir = pathlib.Path(raw_dir)
    assert raw_dir.exists() and raw_dir.is_dir(), f"Invalid raw_dir {raw_dir}."

    # get filenames for this posLabel
    pos_all = getFOVs(
        folder=raw_dir,
        mode=getFOVmode(MDA_mode.value),
        exclude_patterns=None,
        posLabels=[posLabel],
        sanity_check=False,
    )

    if pos_all and posLabel in pos_all.keys():
        # read raw data
        v = pos_all[posLabel]
        if MDA_mode == MDA_save_mode.RAW_STACK:
            data, ChNames = read_MM2_MDA_stack(
                raw_dir=raw_dir, filenames=v, verbose=False
            )
        elif MDA_mode == MDA_save_mode.RAW_SEPARATE:
            data, ChNames = read_MM2_MDA_separate(raw_dir=raw_dir, subDir_name=v[0])
        else:
            raise ValueError(f"MDA_mode {MDA_mode} not supported.")

        # save raw data by channels
        for i, ChName in enumerate(ChNames):
            write_imagej_tif(
                sv_path=os.path.join(
                    raw_dir, "data_analysis", ChName, posLabel + ".tif"
                ),
                data=data[i],
            )

        # print info
        print(
            f"Finished split MDA raw for {posLabel}. (Elapsed time: {time() - t0:.2g} s.)"
        )

        return ChNames
    else:
        # print info
        print(f"Failed to find raw data for {posLabel}.")
        return []


# %% co-registration channels


def reverse_affineMtx(affineMtx: list[list[float]]):
    """
    This function reverse the affine transform matrix
    Args:
        affineMtx: 2D affine transform matrix (2x3)

    Returns:
        reversed affine transform matrix (2x3)
    """
    affineMtx = np.array(affineMtx)

    assert affineMtx.shape == (2, 3), f"Invalid affineMtx shape {affineMtx.shape}."

    scale = affineMtx[:, :-1]
    offset = affineMtx[:, -1]
    scale_inv = np.linalg.inv(scale)
    offset_inv = -1 * np.matmul(scale_inv, offset)
    return np.concatenate([scale_inv, offset_inv[:, np.newaxis]], axis=1)


def get_srcCoords_scipyAffineMtx_2D(
    XYcoords: Iterable, scipy_affineMtx_2D: list[list[float]]
):
    """
    Take a sequence of XY XYcoords in output 2D image,
    return corr. XYcoords. in input image before apply affine matrix

    :param XYcoords: (M, 2) XY coordinate in output image
    :param scipy_affineMtx_2D: affine matrix for scipy
    :return: (M, 2) XY coordinate in input image
    """
    XYcoords = np.asarray(XYcoords)
    scipy_affineMtx_2D = np.asarray(scipy_affineMtx_2D)

    # check inputs
    assert scipy_affineMtx_2D.shape == (
        2,
        3,
    ), f"Invalid affineMtx shape {scipy_affineMtx_2D.shape}."
    assert XYcoords.ndim == 2 and XYcoords.shape[-1] == 2, (
        "Input XYcoords shape MUST be (M,2)"
    )

    XYcoords = XYcoords[:, ::-1]  # reverse XY to YX to match the scipy affine matrix
    XYcoords = np.concatenate([XYcoords, np.ones([XYcoords.shape[0], 1])], axis=1)

    return np.moveaxis(
        np.matmul(np.asarray(scipy_affineMtx_2D), np.moveaxis(XYcoords, -1, 0)),
        0,
        -1,
    )[:, ::-1]


def wrap_affine(
    imgs,
    is_mask: bool,
    scipy_affineMtx_2D: list[list[float]],
    dst_YXshape: tuple[int, int],
    flipY: bool,
    flipX: bool,
    **kwargs,
):
    """
    This function wrap scipy.ndimage.affine_transform to do affine transform on images.

    Args:
        is_mask:
        imgs: input images, at least 2d
        scipy_affineMtx_2D: affine transform matrix (2x3)
        dst_YXshape: YX shape of the output images
        flipY: if True, flip the images along Y axis before affine transform
        flipX: if True, flip the images along X axis before affine transform
        **kwargs: other keyword arguments for tolerant extra inputs

    Returns:
        affined_imgs: affined images, same shape as input except the last two axes
    """
    dst_shape = list(imgs.shape)
    dst_shape[-2:] = dst_YXshape[-2:]

    flip_ax = []
    if flipY:
        flip_ax.append(-2)
    if flipX:
        flip_ax.append(-1)

    if not is_mask:
        if np.issubdtype(imgs.dtype, np.integer) or np.issubdtype(
            imgs.dtype, np.unsignedinteger
        ):
            imgs = imgs.astype(float)

        affine_Mtx = np.diag(np.ones(imgs.ndim + 1))[:-1, :]
        affine_Mtx[-2:, -3:] = np.array(scipy_affineMtx_2D)
        affined_imgs = affine_transform(
            input=imgs if not flip_ax else np.flip(imgs, axis=tuple(flip_ax)),
            matrix=affine_Mtx,
            output_shape=tuple(dst_shape),
        )
    else:
        if not (
            np.issubdtype(imgs.dtype, np.integer)
            or np.issubdtype(imgs.dtype, np.unsignedinteger)
        ):
            if imgs.min() < 0:
                bit_num = ceil(np.log2(np.abs(imgs).max() + 1)) + 1
                typestr = "int"
            else:
                bit_num = ceil(np.log2(np.abs(imgs).max() + 1))
                typestr = "uint"

            if bit_num <= 64:
                bit_num = min(num for num in [8, 16, 32, 64] if num >= bit_num)
                imgs = imgs.astype(f"{typestr}{bit_num}")
                # print(f"convert source imgs (mask) dtype to {imgs.dtype}")

        affined_imgs = np.reshape(
            np.stack(
                [
                    warp(
                        image=img if not flip_ax else np.flip(img, axis=tuple(flip_ax)),
                        inverse_map=get_srcCoords_scipyAffineMtx_2D,
                        output_shape=tuple(dst_YXshape[-2:]),
                        mode="constant",
                        cval=0,
                        order=0,
                        clip=True,
                        preserve_range=True,
                        map_args={"scipy_affineMtx_2D": scipy_affineMtx_2D},
                    )
                    for img in np.reshape(
                        imgs, newshape=(-1, imgs.shape[-2], imgs.shape[-1])
                    )
                ],
                axis=0,
            ),
            newshape=dst_shape,
        )

    return affined_imgs


def coreg_Channels(
    raw_path: str | os.PathLike | pathlib.Path,
    sv_dir: str | os.PathLike | pathlib.Path,
    ChName_toreg: str,
    registration_info_filepath: str | os.PathLike | pathlib.Path,
    chunk_num: int = 1,
    is_mask: bool = False,
) -> list[str]:
    """
    This function co-register channels for one FOV based on the registration information.
    data_analysis_dir/ChName/filename is the source image.
    data_analysis_dir/CoRegged_ChName/filename is the registered image.

    Args:
        is_mask:
        ChName_toreg:  channel name to be registered
        sv_dir:  path to directory to save the registered images
        raw_path:  path to the source image
        registration_info_filepath: path to the registration information file
        chunk_num: number of chunks to split the image for processing
    Returns:
        output_ChNames: channel names of the registered images

    """
    t0 = time()

    # check inputs
    raw_path = pathlib.Path(raw_path)
    sv_dir = pathlib.Path(sv_dir)
    registration_info_filepath = pathlib.Path(registration_info_filepath)

    assert (
        raw_path.exists()
        and raw_path.is_file()
        and raw_path.suffix
        in [
            ".tiff",
            ".tif",
            ".ome.tif",
        ]
    ), f"Invalid raw_path {raw_path}."

    assert (
        registration_info_filepath.exists() and registration_info_filepath.is_file()
    ), f"Invalid registration_info_filepath {registration_info_filepath}."

    with open(registration_info_filepath, "r") as f:
        registration_info = json.load(f)

    # do co-registration for each channel
    output_ChNames = []
    if ChName_toreg in registration_info.keys():
        data, _ = read_imagej_tif(
            img_path=raw_path,
            tolerant_mode=False,
        )

        for reg_detail in registration_info[ChName_toreg]:
            reg_detail["is_mask"] = is_mask

            coregged_data = chunk_process(
                data,
                chunk_num,
                wrap_affine,
                **reg_detail,
            )

            write_imagej_tif(
                sv_path=sv_dir.joinpath(
                    reg_detail["CoRegged_ChName"],
                    raw_path.name,
                ),
                data=coregged_data,
                description=json.dumps(reg_detail, indent=4),
            )
            output_ChNames.append(reg_detail["CoRegged_ChName"])

            # print info
            print(f"Finished Co-reg {ChName_toreg}.")
    else:
        # print info
        print(
            f"Failed to find source image or registration information for {ChName_toreg}."
        )
    print(
        f"Finished Co-registration: {raw_path.name}. (Elapsed time: {time() - t0:.2g} s.)"
    )
    return output_ChNames


# %% phase reconstruction
def reconstruct_Phase(
    raw_path: str | os.PathLike | pathlib.Path,
    sv_path: str | os.PathLike | pathlib.Path,
    phaseRecon_params_filepath: str | os.PathLike | pathlib.Path,
    chunk_num: int = 1,
):
    """
    This function reconstructs phase for one FOV.
    source image is data_analysis_dir/phaseRaw_ChName/filename
    reconstructed image is data_analysis_dir/phaseRecon_ChName/filename

    Args:
        sv_path: path to save the reconstructed phase image
        raw_path: path to polcam raw image
        phaseRecon_params_filepath: path to the phase reconstruction parameters file
        chunk_num: number of chunks to split the image for processing

    Returns:

    """
    t0 = time()

    # check inputs
    raw_path = pathlib.Path(raw_path)
    sv_path = pathlib.Path(sv_path)
    phaseRecon_params_filepath = pathlib.Path(phaseRecon_params_filepath)

    assert (
        raw_path.exists()
        and raw_path.is_file()
        and raw_path.suffix
        in [
            ".tiff",
            ".tif",
            ".ome.tif",
        ]
    ), f"Invalid raw_path {raw_path}."
    assert sv_path.suffix in [
        ".tiff",
        ".tif",
        ".ome.tif",
    ], f"Invalid sv_path {sv_path}."
    assert (
        phaseRecon_params_filepath.exists() and phaseRecon_params_filepath.is_file()
    ), f"Invalid phaseRecon_params_filepath {phaseRecon_params_filepath}."

    # initialize phase recon params and ut
    pDPC_ut = pDPC_Params_GUI()
    pDPC_ut.load_from_json_file(phaseRecon_params_filepath)

    # read phaseRaw
    phaseRaw, _ = read_imagej_tif(
        img_path=raw_path,
        tolerant_mode=False,
    )

    # prepare OTFs
    Hmus, Hphis, S, P, Bkgs, fy, fx = pDPC_ut.gen_OTFs_shortcut(
        rawImgYXSize=phaseRaw.shape[-2:], abundant_output=False
    )

    # define function for doing phase reconstruction
    def reconstruct_phase_procfunc(raw: np.ndarray, **kwargs) -> np.ndarray:
        return deconv_Lsq_Phase(
            imgsF=pDPC_ut.prepare_raw_shortcut(raw=raw)[0],
            OTFs=(Hmus, Hphis),
            reg_p=pDPC_ut.reg_p,
            reg_u=pDPC_ut.reg_u,
        )[0]

    # reconstruct phase via chunk processing
    phaseRecon = chunk_process(
        phaseRaw,
        chunk_num,
        reconstruct_phase_procfunc,
    )

    # calculate pixel size in output image
    px_sz_um = pDPC_ut.px_um * pDPC_ut.binning

    # save results
    write_imagej_tif(
        sv_path=sv_path,
        data=phaseRecon,
        res_info=[
            (None, None, px_sz_um, px_sz_um),
            (tiff.RESUNIT.NONE, tiff.RESUNIT.NONE, "um", "um"),
        ],
        description=json.dumps(asdict(pDPC_ut), indent=4),
    )

    print(
        f"Finished reconstructing phase for {raw_path.name} -> {sv_path.name}. (Elapsed time: {time() - t0:.2g} s.)"
    )


# %% combine channels
def combine_Channels(
    data_analysis_dir: str | os.PathLike | pathlib.Path,
    ChNames: list[str],
    combine_ChName: str,
    filename: str,
):
    """
    This function combines channels for one FOV.
    data_analysis_dir/ChName/filename is the source image.
    data_analysis_dir/Combined_ChName/filename is the combined image.

    Args:
        data_analysis_dir: path to the data_analysis directory
        ChNames: channel names to be combined
        filename: the filename of the source image, usually posLabel.tif
        combine_ChName: name of the combined channel to be saved
    """
    t0 = time()

    # check inputs
    data_analysis_dir = pathlib.Path(data_analysis_dir)
    assert data_analysis_dir.exists() and data_analysis_dir.is_dir(), (
        f"Invalid data_analysis_dir {data_analysis_dir}."
    )
    for ChName in ChNames:
        assert data_analysis_dir.joinpath(ChName, filename).exists(), (
            f"Invalid source image {data_analysis_dir.joinpath(ChName, filename)}."
        )

    # do combination
    combined_data = np.concatenate(
        [
            read_imagej_tif(
                img_path=data_analysis_dir.joinpath(ChName, filename),
                tolerant_mode=False,
            )[0]
            for ChName in ChNames
        ],
        axis=2,
    )

    # save combined data
    write_imagej_tif(
        sv_path=data_analysis_dir.joinpath(
            ("Combined_" + "_".join(ChNames)) if not combine_ChName else combine_ChName,
            filename,
        ),
        data=combined_data,
        description=json.dumps({"ChNames": ChNames}, indent=4),
    )

    print(f"Finished combining: {filename}. (Elapsed time: {time() - t0:.2g} s.)")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(f"sys.argv: {len(sys.argv)}")
        for i, ele in enumerate(sys.argv):
            print(i, ele)

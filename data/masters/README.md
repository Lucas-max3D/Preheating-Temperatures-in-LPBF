# Master recordings

The sidecar files in this directory are the tracking and pre-heat results, one set per
recording. The recordings they describe — 24 HDF5 files, about 25 GB — are deposited on
Zenodo (DOI in `../../CITATION.cff`) and are not in this repository.

Unpack them **here**, beside the sidecars, keeping the file names exactly as deposited:
the apps pair a result with its recording by name.

    344_ P1_Sep_uni_LT_180W_700mms_L6.h5
    344_ P1_Sep_uni_LT_180W_700mms_L6.h5.track.json          <- already here
    344_ P1_Sep_uni_LT_180W_700mms_L6.h5.globalpreheat.json  <- already here
    ...

The leading number is the acquisition index, `P<n>` the sample, then the scan strategy,
the camera preset, the power, the speed, and the layer. Note the space after the leading
number — it is part of the name.

Everything except the tracker needs no recordings at all: the pre-heat viewer, the figure
bundle and the calibration check read only what is already here.

See the "Known defects of the recordings" section of the top-level README before using
them — in particular, two files are mislabelled `HT` and the frame rate must be read from
the header rather than the name.

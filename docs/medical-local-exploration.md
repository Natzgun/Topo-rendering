# Local CT exploration

The default LiST analysis box encloses liver and tumor together. For a local
tumor box, choose **ROI organ: Tumor**, open **Domain / ROI...**, uncheck
**Include related LiST liver + tumor labels**, and choose a physical margin.
The command-line equivalent is `--organ 2 --roi-selected-label --roi-margin-mm 5`.
This encloses all tumor labels; it does not select a single lesion automatically.

For a particular lesion, enable **Custom voxel box** and enter original CT
sample indices: the first sample is included, the end is excluded. Every axis
must contain at least two samples. Custom bounds replace the organ margin;
**Full CT** overrides both. The box is shared across medical algorithms.

Every sample inside participates, including unlabeled surrounding tissue. There
is no resampling or change to HU or patient coordinates. A smaller box changes
the domain and can change connectivity at its boundary: its tree describes the
local box, not the full CT. A physical margin is context, not a clinical margin.

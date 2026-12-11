"""Optional synthetic NIfTI-MRS transport for fixed Osprey."""
import json

import numpy as np

from .fid import lcmodel_fid


def write_synthetic_nifti(path, observation, na):
    import nibabel as nib

    if path.exists() or na<2 or na>len(observation.edit) or na%2:
        raise ValueError("Use a new file and a balanced prefix.")
    g=observation.grid
    columns=np.stack([observation.fids[:na][observation.edit[:na]==state].T for state in (0,1)],axis=-1)
    payload=lcmodel_fid(columns.transpose(1,2,0),g).transpose(2,0,1)
    image=nib.Nifti2Image(payload.reshape((1,1,1,*payload.shape)).astype(np.complex128),np.diag([30.,30.,30.,1.]))
    hdr=image.header
    hdr.set_qform(image.affine,code=1)
    hdr.set_sform(image.affine,code=1)
    hdr.set_xyzt_units("mm","sec")
    hdr["pixdim"][4]=g.dwell_s
    hdr["intent_name"]="mrs_v0_3"
    ext={"SpectrometerFrequency":[g.hz_per_ppm],"ResonantNucleus":["1H"],"EchoTime":g.te_ms/1000.,
         "RepetitionTime":2.,"SequenceName":"MEGA","ProtocolName":"Synthetic Phase 3B",
         "WaterSuppressed":True,"dim_5":"DIM_DYN","dim_6":"DIM_EDIT",
         "dim_6_header":{"EditCondition":["OFF","ON"]}}
    hdr.extensions.append(nib.nifti1.Nifti1Extension(44,json.dumps(ext).encode()))
    nib.save(image,path)

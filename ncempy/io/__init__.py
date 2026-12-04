from pathlib import Path
import numpy as np

from . import dm
from . import ser
from . import emd
from . import mrc
from . import emdVelox
from . import smv
from . import dectris


def read(filename, dataset_num=0, dsetNum=None):
    """Read a dataset from a supported electron microscopy file.

    Parameters
    ----------
    filename : str or pathlib.Path
        The path and name of the file to attempt to load. This chooses the Reader() function based on the file
        suffix.
    dataset_num : int, default 0
        The data set number to load if there are multiple data sets in a file. Implemented for EMD and DM files.
    dsetNum : int, optional
        Deprecated alias for ``dataset_num``, kept for backwards compatibility.
    """
    if dsetNum is not None:
        dataset_num = dsetNum

    out = {}

    # check filename type
    if isinstance(filename, str):
        filename = Path(filename)
    elif isinstance(filename, Path):
        pass
    else:
        raise TypeError('Filename is supposed to be a string or pathlib.Path')

    if not filename.exists():
        raise FileNotFoundError

    # ensure lowercase suffix
    suffix = filename.suffix.lower()

    if suffix == '.ser':
        out = ser.serReader(filename)
    elif suffix in ('.dm3', '.dm4'):
        out = dm.dmReader(filename, dataset_num=dataset_num)
    elif suffix in ('.h5', '.hdf5'):
        try:
            # Try Berkeley EMD
            out = emd.emdReader(filename, dataset_num=dataset_num)
        except emd.NoEmdDataSets:
            # Try Dectris Arina
            out = dectris.dectrisReader(filename)
        except:
            print('ncempy.read: Unknown H5 file.')
            raise
    elif suffix == '.emd':
        try:
            # Try Berkeley EMD
            out = emd.emdReader(filename, dataset_num=dataset_num)
        except emd.NoEmdDataSets:
            # Try Velox EMD
            try:
                out = emdVelox.emdVeloxReader(filename, dataset_num=dataset_num)
            except KeyError:
                print('ncempy.read: Unknown EMD file.')
                raise
    elif suffix in ('.mrc', '.rec', '.st', '.ali'):
        out = mrc.mrcReader(filename)
    elif suffix in ('.smv', '.img'):
        out = smv.smvReader(filename)
    else:
        print('File suffix {} is not recognized.'.format(suffix))
        print('Supported formats are ser, mrc, rec, ali, st, emd, dm3, dm4, smv, img.')

    return out


def list_datasets(filename):
    """List available datasets in a supported file without loading full pixel arrays.

    Parameters
    ----------
    filename : str or pathlib.Path
        Path to the microscopy file.

    Returns
    -------
    list[dict]
        List of dictionaries describing each dataset with keys:
        ``index`` (int), ``name`` (str), ``shape`` (tuple[int, ...] or None),
        ``dtype`` (str or None), and ``format`` (str).
    """
    if isinstance(filename, str):
        filename = Path(filename)
    elif not isinstance(filename, Path):
        raise TypeError('Filename is supposed to be a string or pathlib.Path')

    if not filename.exists():
        raise FileNotFoundError(filename)

    suffix = filename.suffix.lower()

    if suffix in ('.dm3', '.dm4'):
        datasets = []
        with dm.fileDM(filename, on_memory=False) as f:
            start = 1 if f.numObjects > 1 else 0
            for idx, ii in enumerate(range(start, f.numObjects)):
                sh0 = (int(f.zSize2[ii]), int(f.zSize[ii]), int(f.ySize[ii]), int(f.xSize[ii]))
                shape = tuple(s for s in sh0 if s > 1) or (int(f.ySize[ii]), int(f.xSize[ii]))
                tag_name = f.allTags.get(f'.ImageList.{ii + 1}.Name')
                name = str(tag_name) if tag_name else f'Dataset {idx}'
                try:
                    dtype = str(np.dtype(f._DM2NPDataType(f.dataType[ii])))
                except Exception:
                    dtype = None
                datasets.append({
                    'index': idx,
                    'name': name,
                    'shape': shape,
                    'dtype': dtype,
                    'format': 'dm',
                })
        return datasets

    if suffix in ('.emd', '.h5', '.hdf5'):
        try:
            datasets = []
            with emd.fileEMD(filename, readonly=True) as f:
                for idx, group in enumerate(f.list_emds):
                    name = group.name.split('/')[-1] or f'Dataset {idx}'
                    dset = group['data']
                    datasets.append({
                        'index': idx,
                        'name': name,
                        'shape': tuple(int(s) for s in dset.shape),
                        'dtype': str(dset.dtype),
                        'format': 'emd',
                    })
            return datasets
        except emd.NoEmdDataSets:
            if suffix == '.emd':
                datasets = []
                with emdVelox.fileEMDVelox(filename) as f:
                    for idx, group in enumerate(f.list_data):
                        try:
                            md = f.parseMetaData(group)
                            name = md.get('detectorName') or group.name.split('/')[-1]
                        except Exception:
                            name = group.name.split('/')[-1] or f'Dataset {idx}'
                        dset = group['Data']
                        raw_shape = tuple(int(s) for s in dset.shape)
                        shape = tuple(s for s in raw_shape if s > 1) or raw_shape
                        datasets.append({
                            'index': idx,
                            'name': str(name),
                            'shape': shape,
                            'dtype': str(dset.dtype),
                            'format': 'emdVelox',
                        })
                return datasets
            return [{
                'index': 0,
                'name': filename.name,
                'shape': None,
                'dtype': None,
                'format': 'dectris',
            }]

    if suffix in ('.mrc', '.rec', '.st', '.ali'):
        with mrc.fileMRC(filename) as f:
            raw_shape = tuple(int(s) for s in f.dataSize)
            shape = tuple(s for s in raw_shape if s > 1) or raw_shape
            dtype = str(np.dtype(f.dataType)) if getattr(f, 'dataType', None) is not None else None
        return [{
            'index': 0,
            'name': filename.name,
            'shape': shape,
            'dtype': dtype,
            'format': 'mrc',
        }]

    if suffix == '.ser':
        return [{
            'index': 0,
            'name': filename.name,
            'shape': None,
            'dtype': None,
            'format': 'ser',
        }]

    if suffix in ('.smv', '.img'):
        return [{
            'index': 0,
            'name': filename.name,
            'shape': None,
            'dtype': None,
            'format': 'smv',
        }]

    return []

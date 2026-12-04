"""General tests for io module. More in depth testing is done in separate test_.py files for more advanced
capabilities.
"""

import pytest
import tempfile
from pathlib import Path

import numpy as np
import ncempy.io as nio
import ncempy


@pytest.fixture
def data_location():
    # Get the location of the test data files
    test_path = Path(__file__).resolve()
    root_path = test_path.parents[1]
    return root_path / Path('data')


@pytest.fixture
def temp_file():
    tt = tempfile.NamedTemporaryFile(mode='wb')
    tt.close() # need to close the file to use it later
    return Path(tt.name)


def test_import(data_location):
    emd_path = data_location / Path('Acquisition_18.emd')
    dd = ncempy.read(emd_path)
    assert 'data' in dd


def test_emd_berkeley(data_location):
    emd_path = data_location / Path('Acquisition_18.emd')
    with nio.emd.fileEMD(emd_path) as emd0:
        assert len(emd0.list_emds) == 1


def test_dm3_2d(data_location):
    dm_path = data_location / Path('dmTest_float32_nonSquare_diffPixelSize.dm3')
    with nio.dm.fileDM(dm_path) as dm3:
        dd = dm3.getDataset(0)
        assert dd['data'].shape == (64, 128)


def test_dm4_2d(data_location):
    dm_path = data_location / Path('dmTest_float32_nonSquare_diffPixelSize.dm4')
    with nio.dm.fileDM(dm_path) as dm4:
        dd = dm4.getDataset(0)
        assert dd['data'].shape == (64, 128)


def test_dm3_3d(data_location):
    dm_path = data_location / Path('dmTest_3D_int16_64,65,66.dm3')
    with nio.dm.fileDM(dm_path) as dm3:
        dd = dm3.getDataset(0)
        assert dd['data'].shape == (66, 65, 64)


def test_dm4_3d(data_location):
    dm_path = data_location / Path('dmTest_3D_int16_64,65,66.dm4')
    with nio.dm.fileDM(dm_path) as dm4:
        dd = dm4.getDataset(0)
        assert dd['data'].shape == (66, 65, 64)


def test_dm3_spectrum_1d(data_location):
    dm_path = data_location / Path('08_carbon.dm3')
    with nio.dm.fileDM(dm_path) as dm4:
        dd = dm4.getDataset(0)
        dd['data'].shape = 2048


def test_mrc(temp_file):

    # Write out a temporary mrc file
    nio.mrc.mrcWriter(temp_file,
                      np.ones((10, 11, 12), dtype=np.float32),
                      (1, 2, 3))

    assert temp_file.exists() is True

    with nio.mrc.fileMRC(temp_file) as mrc0:
        dd = mrc0.getDataset()
        assert dd['data'].shape == (10, 11, 12)

def test_smv(temp_file):

    # Write out a temporary mrc file
    nio.smv.smvWriter(temp_file,
                      np.ones((10, 11), dtype=np.uint16))

    assert temp_file.exists() is True

    with nio.smv.fileSMV(temp_file) as smv0:
        dd = smv0.getDataset()
        assert dd['data'].shape == (10, 11)

def test_read(data_location):
    """Test the general reader function"""
    all_files = Path(data_location).glob('*.*')
    for file in all_files:
        if file.stem not in ('au_145mm_68kx_microprobe_01_data_000001', 'au_145mm_68kx_microprobe_01'):
            file_dict = nio.read(file)
            if file_dict:
                assert 'data' in file_dict


def test_multi_dataset_emd_and_list_datasets(tmp_path):
    """Verify universal dataset_num, legacy dsetNum, and list_datasets on multi-dataset EMD."""
    emd_path = tmp_path / 'multi.emd'
    arr0 = np.full((12, 16), 1.0, dtype=np.float32)
    arr1 = np.full((20, 24), 5.0, dtype=np.float32)
    dims0 = nio.emd.defaultDims(arr0)
    dims1 = nio.emd.defaultDims(arr1)
    with nio.emd.fileEMD(emd_path, readonly=False) as f:
        f.put_emdgroup('first_channel', arr0, dims0)
        f.put_emdgroup('second_channel', arr1, dims1)

    dsets = ncempy.list_datasets(emd_path)
    assert len(dsets) == 2
    assert dsets[0]['index'] == 0
    assert dsets[0]['name'] == 'first_channel'
    assert dsets[0]['shape'] == (12, 16)
    assert dsets[0]['format'] == 'emd'
    assert dsets[1]['index'] == 1
    assert dsets[1]['name'] == 'second_channel'
    assert dsets[1]['shape'] == (20, 24)

    r0 = ncempy.read(emd_path, dataset_num=0)
    r1 = ncempy.read(emd_path, dataset_num=1)
    r1_legacy = ncempy.read(emd_path, dsetNum=1)
    r1_direct = nio.emd.emdReader(emd_path, dataset_num=1)
    assert r0['data'].shape == (12, 16)
    assert r1['data'].shape == (20, 24)
    assert np.allclose(r1['data'], 5.0)
    assert np.allclose(r1_legacy['data'], 5.0)
    assert np.allclose(r1_direct['data'], 5.0)


def test_dm_dataset_num_and_list_datasets(data_location):
    """Verify dmReader and ncempy.read accept dataset_num and dSetNum, and list_datasets works."""
    dm_path = data_location / 'dmTest_float32_nonSquare_diffPixelSize.dm4'
    dsets = ncempy.list_datasets(dm_path)
    assert len(dsets) >= 1
    assert dsets[0]['index'] == 0
    assert dsets[0]['shape'] == (64, 128)
    assert dsets[0]['format'] == 'dm'

    r_new = ncempy.read(dm_path, dataset_num=0)
    r_dm_new = nio.dm.dmReader(dm_path, dataset_num=0)
    r_dm_old = nio.dm.dmReader(dm_path, dSetNum=0)
    assert r_new['data'].shape == (64, 128)
    assert np.array_equal(r_new['data'], r_dm_new['data'])
    assert np.array_equal(r_new['data'], r_dm_old['data'])


def test_list_datasets_velox_and_mrc(data_location, tmp_path):
    """Verify list_datasets on Velox EMD (if present in test data) and MRC."""
    mrc_path = tmp_path / 'sample.mrc'
    nio.mrc.mrcWriter(mrc_path, np.ones((3, 10, 12), dtype=np.float32), (1, 1, 1))
    mrc_dsets = ncempy.list_datasets(mrc_path)
    assert len(mrc_dsets) == 1
    assert mrc_dsets[0]['format'] == 'mrc'
    assert mrc_dsets[0]['shape'] == (3, 10, 12)

    velox_files = list(data_location.glob('*Velox*.emd')) + list(data_location.glob('*HAADF*.emd'))
    for vf in velox_files:
        vdsets = ncempy.list_datasets(vf)
        assert len(vdsets) >= 1
        assert vdsets[0]['format'] == 'emdVelox'
        assert vdsets[0]['shape'] is not None


def test_filedm_missing_file_clean_destructor(tmp_path):
    """Ensure fileDM.__del__ does not raise AttributeError when file open fails."""
    missing = tmp_path / 'does_not_exist.dm4'
    with pytest.raises(FileNotFoundError):
        nio.dm.fileDM(missing)


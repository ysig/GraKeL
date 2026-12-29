"""Tests for the datasets module."""
# Author: Ioannis Siglidis <y.siglidis@gmail.com>
# License: BSD 3 clause
import multiprocessing
import os
import zipfile

import pytest

from grakel.datasets import base
from grakel.datasets import fetch_dataset


@pytest.fixture
def source(tmp_path, monkeypatch):
    """Let the link of MUTAG lead to a local file, and return its path."""
    path = tmp_path / 'source' / 'MUTAG.zip'
    path.parent.mkdir()
    folder = os.path.join(os.path.dirname(__file__), 'data', 'MUTAG')
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as zip_file:
        for name in os.listdir(folder):
            zip_file.write(os.path.join(folder, name), 'MUTAG/' + name)
    monkeypatch.setitem(base.dataset_metadata['MUTAG'], 'link', path.as_uri())
    return path


def load(data_home):
    """Load MUTAG, and check that it is complete."""
    cwd = os.getcwd()
    dataset = fetch_dataset('MUTAG', verbose=False, data_home=data_home)
    assert len(dataset.data) == len(dataset.target) == 188
    assert sum(len(labels) for _, labels, _ in dataset.data) == 3371
    assert os.getcwd() == cwd


def load_together(link, data_homes, barrier):
    """Load MUTAG into each folder, at the same moment as the other processes."""
    base.dataset_metadata['MUTAG']['link'] = link
    try:
        for data_home in data_homes:
            barrier.wait(60)
            load(data_home)
    except Exception:
        # The others would wait for this process
        barrier.abort()
        raise


def test_fetch_dataset_processes(source, tmp_path):
    """Several processes can load the same dataset at the same time."""
    data_homes = [str(tmp_path / str(i)) for i in range(5)]
    context = multiprocessing.get_context('spawn')
    barrier = context.Barrier(3)
    processes = [context.Process(target=load_together, args=(source.as_uri(), data_homes, barrier))
                 for _ in range(3)]
    for process in processes:
        process.start()
    for process in processes:
        process.join()

    assert [process.exitcode for process in processes] == [0, 0, 0]
    assert all(os.listdir(data_home) == ['MUTAG.zip'] for data_home in data_homes)


@pytest.mark.parametrize('step', ['urlopen', 'copyfileobj', 'read_data'])
def test_fetch_dataset_meanwhile(step, source, tmp_path, monkeypatch):
    """Another process can load the dataset between any two steps of this one."""
    data_home = str(tmp_path / 'home')
    function = getattr(base, step)

    def meanwhile(*args, **kwargs):
        """Load the dataset, then take the step."""
        monkeypatch.setattr(base, step, function)
        load(data_home)
        return function(*args, **kwargs)

    monkeypatch.setattr(base, step, meanwhile)
    load(data_home)
    assert getattr(base, step) is function
    assert os.listdir(data_home) == ['MUTAG.zip']


def test_fetch_dataset_broken_download(source, tmp_path):
    """A download that stops early is not kept, so the next one can work."""
    data_home, cwd, content = str(tmp_path / 'home'), os.getcwd(), source.read_bytes()
    source.write_bytes(content[:len(content)//2])
    with pytest.raises(zipfile.BadZipFile):
        load(data_home)
    assert os.listdir(data_home) == []
    assert os.getcwd() == cwd

    source.write_bytes(content)
    load(data_home)


def test_fetch_dataset_stored(source, tmp_path):
    """A dataset is downloaded once, and only if this is allowed."""
    data_home = str(tmp_path / 'home')
    with pytest.raises(IOError):
        fetch_dataset('MUTAG', verbose=False, data_home=data_home, download_if_missing=False)
    assert not os.path.exists(data_home)

    load(data_home)
    source.unlink()
    load(data_home)

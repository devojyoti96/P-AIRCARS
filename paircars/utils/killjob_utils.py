import getpass
import os
import signal
import subprocess
import time
import traceback
from contextlib import suppress

import numpy as np
import psutil
from distributed import Client

from .basic_utils import check_port_status, get_datadir
from .resource_utils import drop_cache

username = getpass.getuser()


def kill_port(port):
    """
    Kill a running port

    Parameters
    ----------
    port : int
        Port number
    """
    if check_port_status(port) is False:
        print(f"Closing port : {port}.")
        result = subprocess.run(
            ["lsof", "-t", f"-i:{port}"],
            capture_output=True,
            text=True,
            check=False,
        )
        for pid in result.stdout.split():
            os.kill(int(pid), signal.SIGKILL)


def terminate_process_and_children(pid, grace_period=3.0):
    """
    Try to gracefully terminate a process tree, then force kill if needed.
    """
    with suppress(psutil.NoSuchProcess, ProcessLookupError):
        parent = psutil.Process(pid)
        children = parent.children(recursive=True)
        for child in children:
            with suppress(psutil.NoSuchProcess, psutil.AccessDenied):
                child.terminate()
        with suppress(psutil.NoSuchProcess, psutil.AccessDenied):
            parent.terminate()
        _, alive = psutil.wait_procs(
            [parent] + children,
            timeout=grace_period,
        )
        for p in alive:
            with suppress(psutil.NoSuchProcess, psutil.AccessDenied):
                p.kill()


def kill_localscheduler(jobid):
    """
    Kill local scheduler

    Parameters
    ----------
    jobid : int
        P-AIRCARS job ID
    """
    try:
        cachedir = f"{get_datadir()}/{username}"
        os.makedirs(cachedir, exist_ok=True)
        jobfile_name = f"{cachedir}/main_pids_{jobid}.txt"
        if not os.path.exists(jobfile_name):
            print(f"No P-AIRCARS job information available for job ID: {jobid}")
            return
        try:
            results = np.loadtxt(jobfile_name, dtype=str, unpack=True)
            main_pid = int(results[1])
            scheduler_address = str(results[2])
            msdir = str(results[3])
            workdir = str(results[4])
            outdir = str(results[5])
        except (OSError, ValueError, TypeError, IndexError):
            print("Could not read job file.")
            traceback.print_exc()
            return
        try:
            print("Closing Dask cluster....")
            with Client(address=scheduler_address, timeout=30) as client:
                client.shutdown()
        except (OSError, RuntimeError) as e:
            print(f"Could not close Dask cluster at {scheduler_address}: {e}")
        time.sleep(1)
        print(f"Attempting to terminate main PID: {main_pid}")
        terminate_process_and_children(main_pid)
        print("Dropping caches...")
        for directory in (msdir, workdir, outdir, cachedir):
            drop_cache(directory)
        os.remove(jobfile_name)
        print("Cleanup complete.")
    except (OSError, RuntimeError, ValueError, TypeError, psutil.Error):
        print(f"Error in killing P-AIRCARS job: {jobid}")
        traceback.print_exc()
        return


def kill_slurmscheduler(jobid):
    """
    Kill local scheduler

    Parameters
    ----------
    jobid : int
        P-AIRCARS job ID
    """
    try:
        cachedir = f"{get_datadir()}/{username}"
        os.makedirs(cachedir, exist_ok=True)
        jobfile_name = f"{cachedir}/main_pids_{jobid}.txt"
        if not os.path.exists(jobfile_name):
            print(f"No P-AIRCARS job information available for job ID: {jobid}")
            return
        try:
            results = np.loadtxt(jobfile_name, dtype=str, unpack=True)
            main_jobid = int(results[1])
            scheduler_address = str(results[2])
            msdir = str(results[3])
            workdir = str(results[4])
            outdir = str(results[5])
        except (OSError, ValueError, TypeError, IndexError):
            print("Could not read job file.")
            traceback.print_exc()
            return
        try:
            print("Closing Dask cluster....")
            with Client(address=scheduler_address, timeout=30) as client:
                client.shutdown()
        except (OSError, RuntimeError) as e:
            print(f"Could not close Dask cluster at {scheduler_address}: {e}")
        time.sleep(1)
        print(f"Attempting to terminate main SLURM job ID: {main_jobid}")
        subprocess.run(["scancel", str(main_jobid)], check=True)
        print("Dropping caches...")
        for directory in (msdir, workdir, outdir, cachedir):
            drop_cache(directory)
        os.remove(jobfile_name)
        print("Cleanup complete.")
    except (
        OSError,
        RuntimeError,
        ValueError,
        TypeError,
        subprocess.CalledProcessError,
    ):
        print(f"Error in killing P-AIRCARS job: {jobid}")
        traceback.print_exc()
        return

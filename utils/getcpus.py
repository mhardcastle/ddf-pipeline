import os
import psutil

def get_physical_cpus():
    try:
        return len(psutil.Process().cpu_affinity())
    except (AttributeError, NotImplementedError):
        # cpu_affinity() is not implemented on macOS and some BSDs. parset.py
        # calls getcpus() at import, so raising here would make the whole
        # pipeline unimportable on a laptop; fall back to the core count.
        return psutil.cpu_count(logical=False) or psutil.cpu_count() or 1

def getcpus():
    nodefile=os.getenv('PBS_NODEFILE')
    if nodefile and os.path.isfile(nodefile):
        lines=len(open(nodefile).readlines())
        return lines
    else:
        return get_physical_cpus()

"""Launch the OpenFold3 CLI safely inside this sandbox.

Two sandbox-specific fixes, neither of which changes the model or the maths:
  1. AF_UNIX sockets are forbidden here, so the default DataLoader start method
     ('forkserver' on Linux) dies with PermissionError.
  2. Falling back to 'fork' then kills the worker, because forking after CUDA
     initialisation is unsafe.
So run the data pipeline in-process: num_workers = 0, no multiprocessing context.
"""
import sys

from openfold3.core.data.framework import data_module as _dm

_orig_init = _dm.DataModuleConfig.__init__


def _init(self, **kw):
    kw["num_workers"] = 0
    kw["num_workers_validation"] = 0
    kw["persistent_workers"] = False
    kw["multiprocessing_context"] = None
    kw["prefetch_factor"] = None
    kw["prefetch_factor_validation"] = None
    _orig_init(self, **kw)


_dm.DataModuleConfig.__init__ = _init
_dm.DataModuleConfig.safe_multiprocessing_context = staticmethod(lambda ctx, nw: None)

from openfold3.run_openfold import cli  # noqa: E402

if __name__ == "__main__":
    sys.exit(cli())

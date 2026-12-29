"""Run the examples in the package docstrings as tests."""

import doctest
import importlib
import pkgutil

import CryoToolBox as ctb

OPTIONS = (
    doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE | doctest.IGNORE_EXCEPTION_DETAIL
)


def load_tests(loader, tests, ignore):
    """Add the examples of every module; unittest calls this function itself."""
    for info in pkgutil.iter_modules(ctb.__path__):
        module = importlib.import_module(f"CryoToolBox.{info.name}")
        tests.addTests(
            doctest.DocTestSuite(
                module, extraglobs={"ureg": ctb.ureg}, optionflags=OPTIONS
            )
        )
    return tests

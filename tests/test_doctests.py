"""Run the examples in the docstrings as tests."""

import doctest

import CryoToolBox as ctb


def load_tests(loader, tests, ignore):
    """
    Load unit tests and doctests with ellipsis support.

    This function is automatically called by unittest when discovering tests.
    It adds doctests from the ctb.piping module with ellipsis directive enabled.
    """
    # Add doctests with ellipsis and other useful flags
    tests.addTests(
        doctest.DocTestSuite(
            ctb.piping,
            optionflags=doctest.ELLIPSIS
            | doctest.NORMALIZE_WHITESPACE
            | doctest.IGNORE_EXCEPTION_DETAIL,
        )
    )
    return tests

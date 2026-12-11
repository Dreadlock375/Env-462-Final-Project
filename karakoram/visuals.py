"""Compatibility import for the original historical plotting interface."""
import sys
from .figures import historical as _implementation
if __name__ == '__main__':
    _implementation.main()
else:
    sys.modules[__name__] = _implementation

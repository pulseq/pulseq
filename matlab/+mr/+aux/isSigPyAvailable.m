function [packageOK, pythonExe] = isSigPyAvailable()
%ISSIGPYAVAILABLE Test whether Python is available and has SigPy installed
%  This is a reverse compatibility function, which will be removed in
%  future releases

warning('Function isSigPyAvailable() will be removed in future releases, please use isPythonPackageAvailable(package_name) instead.');
[packageOK, pythonExe] = mr.aux.isPythonPackageAvailable('sigpy');

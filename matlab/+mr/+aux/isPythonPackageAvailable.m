function [packageOK, pythonExe] = isPythonPackageAvailable(package_name)
%ISPYTHONPACKAGEAVAILABLE Test whether Python is available and has the
%  specified package installed. If successfull stores a persistent state
%  after the first call to accelerate subsequent checks; use clear GLOBALS
%  to reset the persistent state. 

persistent static_pythonExeStruct;

if isstruct (static_pythonExeStruct) && isfield(static_pythonExeStruct,package_name)
    packageOK=true;
    pythonExe=static_pythonExeStruct.(package_name);
    return;
end

executables = {'python3', 'python', 'py'};
test_commands = {'which -a', 'where'};
exes = {};

if ispc
  null_out = 'nul';
  test_commands=test_commands(2:end); % there is no which on Windows anyway...
else
  null_out = '/dev/null';
end

for c=1:length(test_commands)
    for e=1:length(executables)
        cmd=sprintf('%s %s 2>%s',test_commands{c},executables{e},null_out);
        [status, output] = system(cmd);
        if status~=0, continue; end
        lines = regexp(output,'\n','split');
        for l=1:length(lines)
            exe=mr.aux.strstrip(lines{l});
            if isempty(exe), continue; end
            % expand tilde to home directory or user profile
            if strcmp(exe(1:2), '~/') || strcmp(exe(1:2), '~\')
                if ispc()
                    exe = fullfile(getenv('USERPROFILE'), exe(3:end)); 
                else
                    exe = fullfile(getenv('HOME'), exe(3:end)); 
                end
            end
            % test for Python with the provided package name
            cmd=sprintf('"%s" -c "import %s" 2>%s',exe,package_name,null_out);
            [status, output] = system(cmd);
            if status ~= 0, continue; end
            % found it!
            packageOK=true;
            pythonExe=exe;
            static_pythonExeStruct.(package_name)=exe;
            return;
        end
    end
end

% did't find python or functional requiested package
packageOK = false;
pythonExe = '';

end

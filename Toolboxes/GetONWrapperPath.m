function [path] = GetONWrapperPath()
%GETONWRAPPERPATH Returns the path to the OPENNNURBS Wrapper library
%The library is expected in a folder named 'OpenNURBSWrapper' located in the same folder as this .m file

	currentFile = mfilename('fullpath');	
	[currentDir,~,~] = fileparts(currentFile);
	
	path = fullfile(currentDir, 'OpenNURBSWrapper');
end


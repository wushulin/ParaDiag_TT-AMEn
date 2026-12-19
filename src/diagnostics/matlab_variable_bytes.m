function bytes = matlab_variable_bytes(value)
%MATLAB_VARIABLE_BYTES Returns the current in-memory byte count of a MATLAB variable.
probe = value; %#ok<NASGU>
info = whos('probe');
bytes = double(info.bytes);
end

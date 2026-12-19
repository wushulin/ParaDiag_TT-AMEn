function value=hardware_id()
%HARDWARE_ID Return an identifier for the processor, MATLAB release, and thread count.
threads=NaN;
try
    threads=maxNumCompThreads;
catch
end
processor=getenv('PROCESSOR_IDENTIFIER');
if isempty(processor), processor='unknown-cpu'; end
value=sprintf('%s|%s|MATLAB-%s|threads-%g',computer,processor, ...
    version('-release'),threads);
end

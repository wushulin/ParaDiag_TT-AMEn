function label=alpha_label_token(alpha)
%ALPHA_LABEL_TOKEN Stable identifier used in formal case IDs and filenames.
label=['a' strrep(sprintf('%.12g',alpha),'.','p')];
label=strrep(label,'-','m');
label=strrep(label,'+','p');
end

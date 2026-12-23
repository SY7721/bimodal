function no_nan=clearnan(have_nan)
%%去掉nan值
no_nan=have_nan(~isnan(have_nan));
end

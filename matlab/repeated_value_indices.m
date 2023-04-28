function [number_of_rep,rep_val]=repeated_value_indices(a)
diff(a)
 i = find(diff(a))
 ii=[0 ;i];
number_of_rep=diff(ii)
number_of_repi=find(number_of_rep~=1)
number_of_rep=number_of_rep(number_of_rep~=1);
aa=a(1:end);
rep_val=(number_of_repi);

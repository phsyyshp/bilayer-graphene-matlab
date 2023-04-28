function miminimumis=minimumval(k)
aa=k(1);
k=k(k<k(1));
if length(k)==0
    miminimumis=aa;

else
    %      miminimumis=aa;
    miminimumis=minimumval(k);

end

end
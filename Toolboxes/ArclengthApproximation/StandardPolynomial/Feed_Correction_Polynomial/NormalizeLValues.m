function Lvalues_normalized = NormalizeLValues(Lvalues)
Lvalues_normalized = zeros(1,size(Lvalues,2));

%TODO:: Check for length of array
assert(numel(Lvalues)>1, "NormalizeLValues: Got array of length one")
s_0 = Lvalues(1);
s_N = Lvalues(end);

for i = 1:size(Lvalues,2)
    Lvalues_normalized(1,i) = (Lvalues(1,i)-s_0)/(s_N-s_0);
end
end
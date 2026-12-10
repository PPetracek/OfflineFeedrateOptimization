function value = ObjFunc(x)
value = 0;    
for i = 1:numel(x)
       value = value - x(i);
end

end
function table = Gray_map(B)
% to  generate a table for Gray mapping of B bits
% recursive, binary reflection approach

table = zeros(2^B,B);
X = [0; 1];     % initial mapping for 1 bit
for m = 2 : B
    L_X = size(X,1);
    X = [zeros(L_X,1) X; ones(L_X,1) flipud(X)];
end
table = X;
return;

% Data
X = [109.0 110.9  94.2 125.9;
     104.9 113.4 110.1 138.0;
     151.8 160.9 111.9 145.0];

% Raw generators as columns
u0 = [1; 1; 1];  u1 = [1; -1; 0];  u2 = [1; 1; -2];
v0 = [1; 1; 1; 1];
v1 = [1; -1; 0; 0];  v2 = [1; 1; -2; 0];  v3 = [1; 1; 1; 3];

% Outer product matrices
B00 = u0 * v0.';    % grand
B10 = u1 * v0.';    B20 = u2 * v0.';                           % row
B01 = u0 * v1.';    B02 = u0 * v2.';    B03 = u0 * v3.';       % col raw
B11 = u1 * v1.';    B12 = u1 * v2.';    B13 = u1 * v3.';       % int raw
B21 = u2 * v1.';    B22 = u2 * v2.';    B23 = u2 * v3.';       % int raw

% Matrix level Gram Schmidt to remove overlaps
alpha_col = inner(B03,B00) / inner(B00,B00);       
B03p = B03 - alpha_col * B00;                       % column basis fixed

alpha_13 = inner(B13,B10) / inner(B10,B10);         
alpha_23 = inner(B23,B20) / inner(B20,B20);        
B13p = B13 - alpha_13 * B10;                         % interaction basis fixed
B23p = B23 - alpha_23 * B20;

% Project each block from X directly, then sum
Xg = project_from_B({B00}, X);
Xr = project_from_B({B10, B20}, X);
Xc = project_from_B({B01, B02, B03p}, X);
Xi = project_from_B({B11, B12, B13p, B21, B22, B23p}, X);

disp(Xg), disp(Xr), disp(Xc), disp(Xi)
disp('check:'); disp(norm(X - (Xg + Xr + Xc + Xi), 'fro'))

% --- helpers that use only matrices ---
function s = inner(A,B), s = sum(sum(A.*B)); end

function Xproj = project_from_B(Bcells, X)
    K = numel(Bcells);
    G = zeros(K,K);
    s = zeros(K,1);
    for a = 1:K
        Ba = Bcells{a};
        s(a) = sum(sum(Ba.*X));
        for b = 1:K
            Bb = Bcells{b};
            G(a,b) = sum(sum(Ba.*Bb));
        end
    end
    coeff = G \ s;      
    Xproj = zeros(size(X));
    for k = 1:K
        Xproj = Xproj + coeff(k) * Bcells{k};
    end
end

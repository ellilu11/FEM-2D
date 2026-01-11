% Elliot Lu

%% Initialize variables
eps = 1;
beta = 0;
k0 = 5;
rho0 = 1;
rho1 = 0.5;
Ez_i = 1;

%% Read and orient mesh, and find boundary nodes/elements
verts = dlmread("mesh/ring_vertices.txt");
nverts = size(verts,1);

face2vert = dlmread("mesh/ring_faces.txt");
nfaces = size(face2vert,1);

orient;
boundarycmplx;

%% Construct K matrix and b vector
K = zeros(nverts);
bvec = zeros(nverts,1);

for faceIdx = 1:nfaces
    vof = zeros(3);
    for i = 1:3
        vof(i,:) = verts(face2vert(faceIdx,i),:);
    end
    area = triarea( vof(1,:), vof(2,:), vof(3,:) );
    coeff = tricoeff( vof(1,:), vof(2,:), vof(3,:) );
    
    if (faceOnBndry(faceIdx))
        for eof = 1:3
            edge = face2edge(faceIdx,eof);
            if (edgeOnBndry(edge))
                vIdx1 = edge2vert(edge,1);
                vIdx2 = edge2vert(edge,2);
                leng = norm(verts(vIdx1,:) - verts(vIdx2,:));
            end
        end
    else leng = 0;
    end
    
    Kof = zeros(nverts);
    for i = 1:3
        for j = 1:3
            vIdx1 = face2vert(faceIdx,i);
            vIdx2 = face2vert(faceIdx,j);
            Kof(vIdx1, vIdx2) = eps / ( 4 * area ) * ...
                (coeff(2,i) * coeff(2,j) + coeff(3,i) * coeff(3,j)) + ...
                beta * area / 12; % missing \delta_{ij} ? 
            
            % add term for ABC on outer boundary
            if (vertOnBndry(vIdx1) && vertOnBndry(vIdx2))
                if (vIdx1 == vIdx2)
                    mult = 1/3;
                else
                    mult = 1/6;
                end
                Kof(vIdx1, vIdx2) = Kof(vIdx1, vIdx2) + ...
                    eps * leng * mult * ( 1i*k0 + 1/(2*rho0) ); 
            end
        end
    end
    
    K = K + Kof;
   
    % Dirichlet inner boundary goes to b (RHS)
    if (faceOnBndry2(faceIdx))
        bvecof = zeros(nverts,1);
        for i = 1:3
            vIdx = face2vert(faceIdx,i);
            if (~vertOnBndry2(vIdx))
                for j = [1:i-1,i+1:3] % exclude j = i
                    vIdx2 = face2vert(faceIdx,j);
                    assert(vertOnBndry2(vIdx2) == 1);
                    
                    % Assume incident wave traveling in x direction
                    vert = verts(vIdx2,:);
                    phi = atan2(vert(2), vert(1));
                    Ez_i2 = Ez_i * exp( -1i * k0 * rho1 * cos(phi) );
                    
                    bvecof(vIdx) = bvecof(vIdx) + Ez_i2 * eps / ( 4 * area ) * ...
                        (coeff(2,i) * coeff(2,j) + coeff(3,i) * coeff(3,j));
                end
            end
        end
        bvec = bvec + bvecof;
    end
end
% Remove rows/columns in K and bvec corresponding to nodes on the Dirichlet 
% inner boundary
vobLog = logical(vertOnBndry2);
K(vobLog,:) = [];
K(:,vobLog) = [];
bvec(vobLog) = [];

%% Solve for reflected Ez
% Ez_r2 = K \ bvec;

assert(issymmetric(K));
assert(~(sum(eigs(K))<= 0));
R = cholesky(K);
Ez_r2 = bkwdsolve(R, frwdsolve(R', bvec))';

% Add Dirichlet boundary values back to reflected Ez
Ez_r = zeros(nverts,1);
intvIdx = 0;
for vIdx = 1:nverts
    if (vertOnBndry2(vIdx))
        vert = verts(vIdx,:);
        phi = atan2(vert(2), vert(1));
        Ez_i2 = Ez_i * exp( 1i * k0 * rho1 * cos(phi) );
        
        Ez_r(vIdx) = -Ez_i2;
    else
        intvIdx = intvIdx + 1;
        Ez_r(vIdx) = Ez_r2(intvIdx);
    end
end

Ez_r = abs(Ez_r);

%% Plot reflected Ez
tri = delaunay(verts(:,2),verts(:,1));
close;
figure(1)
triplot(tri,verts(:,2),verts(:,1))
pause(1);
tricontf(verts(:,2),verts(:,1),tri,Ez_r);
% trisurf(tri,verts(:,1),verts(:,2),Ez_r);

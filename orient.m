%% flip orientation of some randomly selected faces (for testing only)
nflips = 0;
for i=1:nflips
    faceIdx = randi([1 nfaces]);
    face2vert(faceIdx,1:2) = flip(face2vert(faceIdx,1:2));
end

%% Compute edge2face and face2edge maps

% Find all edges, including duplicates, and records the owner of each 
% edge in the 3rd column
edges = zeros(0,3);
for faceIdx = 1:nfaces
    for eof = 1:3 % eof = edge of face
        edges = vertcat(edges, ...
                       [face2vert(faceIdx,eof), face2vert(faceIdx, mod(eof,3)+1), ...
                       faceIdx]);
    end
end

% Sort edges, first by column then by row
edges(:,1:2) = sort(edges(:,1:2),2);
edges = sortrows(edges);
edge2vert = unique(edges(:,1:2),'rows'); % Needed later to find boundary verts

% Compute edge2face and face2edge maps
etf = zeros(1,2);
nedges = 3*nfaces;
edge2face = [edges(1,3), 0];
edgeIdx = 1;
for i = 2:nedges
    if ( edgeequal(edges(i-1,1:2), edges(i,1:2)) )
        edge2face(edgeIdx,2) = edges(i,3);
    else
        edge2face = vertcat(edge2face, [edges(i,3), 0]);
        edgeIdx = edgeIdx + 1;
    end
end

nedges = length(edge2face);
eof = ones(nfaces,1);
face2edge = zeros(nfaces,3);
for edgeIdx = 1:nedges
    face1 = edge2face(edgeIdx,1);
    face2 = edge2face(edgeIdx,2);
    face2edge(face1,eof(face1)) = edgeIdx;
    eof(face1) = eof(face1) + 1;
    if (face2)
        face2edge(face2,eof(face2)) = edgeIdx;
        eof(face2) = eof(face2) + 1;
    end
end

%% Pass through all faces, reordering vertices based on edges
startingFace = 1;
nextFaces = zeros(nfaces,1);
nextFaces(1) = startingFace;
flag = zeros(nfaces,1);
flag(startingFace) = 1;
faceIdx = 1; nextFacesIdx = 1;

while ( faceIdx < nfaces )
    face = nextFaces(faceIdx);
    for eof = 1:3
        edge = face2edge(face,eof);
        if (edge2face(edge,1) == face)
            face2 = edge2face(edge,2);
        elseif (edge2face(edge,2) == face)
            face2 = edge2face(edge,1);
        else
            error('Incorrect face and edge mappings!');
        end
        
        if (face2 && ~flag(face2))
            hasCommonEdge = 0;
            verts1 = [face2vert(face,:), face2vert(face,1)];
            verts2 = [face2vert(face2,:), face2vert(face2,1)];
            for i = 1:3
                for j = 1:3
                    if (edgeequal( verts1(i:i+1), verts2(j:j+1)) )
                        hasCommonEdge = hasCommonEdge + 1;
                    end
                end
            end
            assert(hasCommonEdge <= 1);
            if (hasCommonEdge)
                face2vert(face2,1:2) = flip(face2vert(face2,1:2));
            end
            nextFacesIdx = nextFacesIdx + 1;
            nextFaces(nextFacesIdx) = face2;
            flag(face2) = 1;
        end
    end
    faceIdx = faceIdx + 1;
end

% nextFace2Verts = zeros(nfaces,4);
% for i=1:nfaces
%    nextFace2Verts(i,1) = nextFaces(i);
%    nextFace2Verts(i,2:4) = face2vert(nextFaces(i),:); 
% end
% nextFace2Verts

%% Check if cross products have same sign
cvecs = zeros(nfaces, 3);
for faceIdx = 1:nfaces
    vof = face2vert(faceIdx,:);
    vec1 = verts(vof(2),:) - verts(vof(1),:);
    vec2 = verts(vof(3),:) - verts(vof(1),:);
    cvecs(faceIdx,:) = cross(vec1, vec2);
end
assert(all(sign(cvecs(:,3)) == sign(cvecs(1,3))))
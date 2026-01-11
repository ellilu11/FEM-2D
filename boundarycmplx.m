% Finds faces/vertices on the two boundaries of a non-simply connected 
% region of genus 1, i.e. one with a single hole

% Find all edges on either boundary
bndryE2v = zeros(0,3);
for edgeIdx = 1:nedges
    if (~edge2face(edgeIdx,2))
        bndryE2v = vertcat(bndryE2v, [edge2vert(edgeIdx,:), edgeIdx]);
    end
end

% Find all edges belonging to boundary 1, while removing all such edges
% from the list of boundary edges
edgeOnBndry = zeros(nedges,1);
edgeOnBndry2 = edgeOnBndry;
bndryVerts = bndryE2v(1,:);
lengthPrev = 0;
while (lengthPrev ~= size(bndryE2v,1))
    lengthPrev = size(bndryE2v,1);
    for edgeIdx = 1:lengthPrev
        if (~isempty(intersect(bndryVerts,bndryE2v(edgeIdx,1:2))))
            bndryVerts = union(bndryVerts,bndryE2v(edgeIdx,1:2));
            edgeOnBndry(bndryE2v(edgeIdx,3)) = 1;
            bndryE2v(edgeIdx,3) = 0;
        end
    end
    bndryE2v(bndryE2v(:,3) == 0,:) = [];
end
edgeOnBndry2(bndryE2v(:,3)) = 1;
% Since there is only 1 hole, we stop here. Otherwise repeat the above
% process for this new list of boundary edges, which has edges belonging to
% boundary 1 removed

% Find faces and vertices belonging to either boundary
faceOnBndry = zeros(nfaces,1);
vertOnBndry = zeros(nverts,1);
faceOnBndry2 = zeros(nfaces,1);
vertOnBndry2 = zeros(nverts,1);
for edgeIdx = 1:nedges
    if edgeOnBndry(edgeIdx)
        assert(edge2face(edgeIdx,2) == 0);
        faceOnBndry(edge2face(edgeIdx,1)) = 1;
        vertOnBndry(edge2vert(edgeIdx,1:2)) = 1;
    elseif edgeOnBndry2(edgeIdx)
        assert(edge2face(edgeIdx,2) == 0);
        faceOnBndry2(edge2face(edgeIdx,1)) = 1;
        vertOnBndry2(edge2vert(edgeIdx,1:2)) = 1;
    end
end

% norms = zeros(sum(vertOnBndry2),1);
% vIdx = 0;
% for i = 1:nverts
%     if (vertOnBndry2(i))
%         vIdx = vIdx + 1;
%         norms(vIdx) = norm(verts(i,:));
%     end
% end
% norms
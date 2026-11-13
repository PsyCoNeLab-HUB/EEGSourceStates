function [thresholded_mat]=threshold_FCmat(C,thresh,meth)

% This function thresholds the FC matrix according to different methods.
% Possible methods :
% - thresh_abs; threshold=0.93 means that we want to display all nodes with connections value higher than 0.93*max(connectivity values) ==> so components will have varied number of nodes depending on connectivities values
% - thresh_val; threshold=0.93 means that we want to display all nodes having a strength higher than 0.93*max(all node_strength values) ==> so components will have varied number of nodes depending on node strength values
% - thresh_node; threshold=0.93 means that we want to display the (floor(0.93*total_nb_nodes)) nodes that have the highest node strength values ==> so all components will have this fixed number of nodes with the strongest node strength values
% - thresh_conn; threshold=0.93 means that we want to display the top
% x=floor((1-0.93)*(nROI*(nROI-1)/2)) edges with the highest FC values
%
% Output: the matrix with the edges kept (symmetric) and NaN elsewhere.
% Every method returns the thresholded matrix; 'thresh_conn' ignores the
% diagonal and keeps exactly the top edges when values are tied; the number
% of edges is not lowered by rounding ((1 - 0.8) * 15 is 2.9999...); node
% strengths ignore the diagonal; vectorised.

nROI=size(C,1);
C(1:nROI+1:end) = 0;
%nodes strength
nodeStrength = sum(abs(C),1);

if(strcmp(meth,'thresh_abs'))
    limit = max(abs(C(:)))*thresh;
    mask = abs(C) >= limit & limit > 0;
elseif(strcmp(meth,'thresh_val'))
    keep = nodeStrength > thresh*max(nodeStrength);
    mask = keep' & keep & C ~= 0;
elseif(strcmp(meth,'thresh_node'))
    [~,ind]=sort(nodeStrength,'descend');
    I=ind(1:min(nROI,1+floor((1-thresh)*nROI)));
    keep = false(1,nROI); keep(I) = true;
    mask = keep' & keep & C ~= 0;
elseif(strcmp(meth,'thresh_conn'))
    up = find(triu(true(nROI),1));
    nkeep = floor((1-thresh)*(nROI*(nROI-1)/2) + 1e-9);   % 1 - 0.8 = 0.19999...: floor would drop one edge
    [~,order] = sort(abs(C(up)),'descend');
    mask = false(nROI);
    mask(up(order(1:min(nkeep,numel(up))))) = true;
    mask = mask | mask';
else
    error('threshold_FCmat:method', 'Unknown method %s', meth);
end
thresholded_mat = C;
thresholded_mat(~mask) = NaN;

end

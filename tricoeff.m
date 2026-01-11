function coeff = tricoeff( r1, r2, r3 )
    coeff = zeros(3);
%     coeff(2,1) = r2(2) - r3(2);
%     coeff(2,2) = r3(2) - r1(2);
%     coeff(2,3) = r1(2) - r2(2);
%     
%     coeff(3,1) = r3(1) - r2(1);
%     coeff(3,2) = r1(1) - r3(1);
%     coeff(3,3) = r2(1) - r1(1);
    
    coeff(1,:) = cross( [r1(1) r2(1) r3(1)], [r1(2) r2(2) r3(2)] );
    coeff(2,:) = cross( [r1(2) r2(2) r3(2)], ones(3,1) );
    coeff(3,:) = cross( ones(3,1), [r1(1) r2(1) r3(1)] );

end
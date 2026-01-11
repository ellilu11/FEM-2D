function area = triarea( r1, r2, r3 )
    area = norm( cross( r2-r1, r3-r1 ) ) / 2;
end
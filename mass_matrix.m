function M=mass_matrix(t,y,VSI,VP)
VG=y(1);
M=diag([1,VG,VG,VG,VG,VG,VSI,VP]);
end

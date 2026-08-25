function points = isymreg_create_2d_mesh(first_axis,second_axis)

[first_grid,second_grid] = meshgrid(first_axis,second_axis);
points = [first_grid(:),second_grid(:)];

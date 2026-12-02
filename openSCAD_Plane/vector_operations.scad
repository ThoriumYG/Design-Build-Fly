function quicksort(arr) = !(len(arr)>0) ? [] : let(
    pivot   = arr[floor(len(arr)/2)],
    lesser  = [ for (y = arr) if (y  < pivot) y ],
    equal   = [ for (y = arr) if (y == pivot) y ],
    greater = [ for (y = arr) if (y  > pivot) y ]
) concat(
    quicksort(lesser), equal, quicksort(greater)
);


function remove_zeros(arr) = (
    [for (x = arr) if (x != 0) x]
);

function vector_contains(arr, value) = (
    0 < len([for(x=arr) if (x == value) 1])
);

function remove_adjacent_duplicates(arr) =
    [for (i = [0 : len(arr) - 1]) if (arr[i] != arr[i + 1]) arr[i]];

function unique(arr) = (
    remove_adjacent_duplicates(quicksort(arr))
);
function vector_rotation_y(arr, angle) = [
    cos(angle) * arr.x - sin(angle) * arr.z,
    arr.y,
    sin(angle) * arr.x + cos(angle) * arr.z
];
function reverse_vector(arr) = [for (ii = [len(arr)-1:-1:0]) arr[ii]];
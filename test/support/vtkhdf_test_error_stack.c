#include <hdf5.h>
#include <string.h>

static herr_t find_file_create_error(unsigned index, const H5E_error2_t *error, void *data)
{
    (void)index;
    if (strcmp(error->func_name, "H5Fcreate") == 0)
        *(int *)data = 1;
    return 0;
}

int vtkhdf_test_has_file_create_error(void)
{
    int found = 0;
    if (H5Ewalk2(H5E_DEFAULT, H5E_WALK_DOWNWARD, find_file_create_error, &found) < 0)
        return -1;
    return found;
}

static herr_t fail_property_creation(const char *name, size_t size, void *value)
{
    (void)name;
    (void)size;
    (void)value;
    return -1;
}

int vtkhdf_test_fail_file_access_setup(void)
{
    int value = 0;
    return H5Pregister2(H5P_FILE_ACCESS, "fvtkhdf_test_failure", sizeof(value), &value,
                        fail_property_creation, NULL, NULL, NULL, NULL, NULL, NULL);
}

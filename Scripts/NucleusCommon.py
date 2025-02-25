import numpy as np
import pandas as pd


def compute_rotation_matrix(major_axis):
    # Desired direction is z-axis [0, 0, -1]
    z_axis = np.array([0, 0, -1])

    # Cross product to find the rotation axis
    axis = np.cross(major_axis, z_axis)
    axis_norm = np.linalg.norm(axis)

    if axis_norm != 0:
        axis = axis / axis_norm

    # Angle between major_axis and z-axis
    angle = np.arccos(np.dot(major_axis, z_axis) / np.linalg.norm(major_axis))

    # Rodrigues' rotation formula for the rotation matrix
    K = np.array([[0, -axis[2], axis[1]],
                  [axis[2], 0, -axis[0]],
                  [-axis[1], axis[0], 0]])

    I = np.eye(3)
    R = I + np.sin(angle) * K + (1 - np.cos(angle)) * np.dot(K, K)

    return R

def rotate_points(points, rotation_matrix):
    # Rotate all points using the rotation matrix
    rotated_points = np.dot(points, rotation_matrix.T)
    return rotated_points


def compute_major_axis(points):
    # Centralizing the data (subtract the mean of each column)
    mean = np.mean(points, axis=0)
    centralized_points = points - mean

    # Calculating the covariance matrix
    cov_matrix = np.cov(centralized_points, rowvar=False)

    # Performing eigenvalue decomposition
    eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)

    # Identifying the major axis (eigenvector corresponding to the largest eigenvalue)
    major_axis = eigenvectors[:, np.argmax(eigenvalues)]

    return major_axis, centralized_points, mean


def rotate_and_center_points(points, rotation_matrix, mean):
    # Rotate all points using the rotation matrix
    centered_points = points - mean
    rotated_points = np.dot(centered_points, rotation_matrix.T)
    return rotated_points


def load_trayectory_data(file, clean_data=True):
    # read by default 1st sheet of an excel file
    dataframe1 = pd.read_excel(file)
    dataframe1.fillna(-666, inplace=True)
    dataframe1 = dataframe1.drop(dataframe1.columns[0], axis=1)

    num_rows, num_time_points = dataframe1.shape
    third = num_rows // 3
    # Check if the row number is divisible by 3
    print("Dataframe size:", dataframe1.shape)
    print("NumRows: ", num_rows)
    if num_rows % 3 != 0:
        print("Error, we cannot didive the number of rows by 3")
        raise ValueError("The number of rows in the CSV file must be divisible by 3")

    # Split the DataFrame into x, y, and z components
    x_points = dataframe1.iloc[:third, :].values
    y_points = dataframe1.iloc[third:2*third, :].values
    z_points = dataframe1.iloc[2*third:, :].values

    ## Clean the data
    if clean_data:
        x_mean = np.mean(x_points[x_points > 0])
        y_mean = np.mean(y_points[y_points > 0])
        z_mean = np.mean(z_points[z_points > 0])
        # Replace -666 values with the mean
        #x_points[x_points < -100] = x_mean
        #y_points[y_points < -100] = y_mean
        #z_points[z_points < -100] = z_mean
        print(x_points.shape, y_points.shape, z_points.shape)
        mask = np.all((x_points >= 0) & (y_points >= 0) & (z_points >= 0), axis=1)
        x_points = x_points[mask]
        y_points = y_points[mask]
        z_points = z_points[mask]
        print(x_points.shape, y_points.shape, z_points.shape)

    matrix_3d = np.stack([x_points, y_points, z_points], axis=2)
    matrix_3d = matrix_3d.transpose(1, 0, 2)

    return matrix_3d

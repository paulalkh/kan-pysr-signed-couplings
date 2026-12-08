import numpy as np
import pandas as pd
from sklearn.preprocessing import MinMaxScaler

import config

def compute_data_properties(states, variable_names):
    props = {}
    for i, name in enumerate(variable_names):
        ts = states[:, i]
        d = np.diff(ts)
        sc = int(np.sum(np.diff(np.sign(d)) != 0))
        props[name] = {
            'oscillates': sc >= config.OSCILLATION_MIN_SIGN_CHANGES,
            'monotonic_decrease': bool(np.all(d <= 0)),
            'monotonic_increase': bool(np.all(d >= 0)),
            'min': float(ts.min()), 'max': float(ts.max()),
            'sign_changes': sc,
        }
    return props

def normalize(data):
    
    scaler = MinMaxScaler()
    scaled = scaler.fit_transform(data)
    return scaled, scaler

# if irregular values, new values are interpolated to reduce uncertainty

def interpolate_irregular(t, data, n_points=None):

    if n_points is None:
        n_points = len(t)  # same number of points as input

    t_regular = np.linspace(t[0], t[-1], n_points) # creating grid for time span
    n_vars = data.shape[1]
    states_regular = np.zeros((n_points, n_vars)) # empty array

    for i in range(n_vars):
        states_regular[:, i] = np.interp(t_regular, t, data[:, i]) # interpolating missing values

    return t_regular, states_regular

#filling in missing values if NaN

def fill_missing(data):

    df = pd.DataFrame(data)      # numpy to pandas
    
    df = df.interpolate(method='linear')
    df = df.bfill()
    
    result = df.to_numpy()        # pandas to numpy

    return result

class Encoder:
    def __init__(self):
        self.scaler = None
    
    def fit_transform(self, t, data, n_points=None):
        data = fill_missing(data)
        t_regular, data = interpolate_irregular(t, data, n_points)
        data, self.scaler = normalize(data)
        
        return t_regular, data
        
    
    def inverse_transform(self, data):
        return self.scaler.inverse_transform(data)
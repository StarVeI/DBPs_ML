"""Inference-only class required to load the original frozen joblib models."""

import numpy as np


class Model:
    """Compatibility with the original `learning.Model` pickle identity."""

    def matrix(self, features):
        if not features.columns.is_unique or set(features.columns) != set(self.columns):
            raise ValueError("Feature schema differs from the frozen model")
        values = features.loc[:, self.columns].to_numpy(float)
        if np.isinf(values).any():
            raise ValueError("Infinite feature value")
        if self.name == "TW15_D6":
            return values
        if self.name != "ET_L3":
            raise ValueError(f"Unsupported frozen model family: {self.name}")
        active = values[:, self.active]
        matrix = np.column_stack([
            np.where(np.isnan(active), self.medians, active),
            np.isnan(values).astype(float),
        ])
        if self.location is not None:
            matrix = (matrix - self.location) / self.spread
        return matrix

    def predict(self, features):
        values = self.matrix(features)
        result = (
            np.full(len(features), self.constant)
            if self.constant is not None
            else self.estimator.predict(values)
        )
        return np.asarray(result) * self.target_scale + self.target_shift

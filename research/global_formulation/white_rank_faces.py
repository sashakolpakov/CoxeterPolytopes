"""Match the size and coarse payments of two-faces to one common white-rank histogram."""
from . import uniform_white_rank_payment as payments, shared_white_face_histogram as faces

SCALAR_THRESHOLDS = tuple(range(1,payments.N//2))


SOURCES = tuple(sorted(set((*payments.SOURCES, *faces.SOURCES,
    "research/global_formulation/uniform_white_rank_payment.py",
    "research/global_formulation/shared_white_face_histogram.py"))))


def local_checks():
    return dict(payments=payments.local_checks(), face_histogram=faces.local_checks())


def extend(parent, point):
    # The joint populations below handle the unique-large-component regime.
    # Retain explicit scalar envelopes for the smaller cutoffs.
    with_payments, prices = payments.extend(parent, point, thresholds=SCALAR_THRESHOLDS)
    child, histogram = faces.extend(with_payments)
    return child, dict(payments=prices, face_histogram=histogram)


def verify_pricing(parent, point, details):
    return payments.verify_pricing(parent, point, details["payments"], thresholds=SCALAR_THRESHOLDS)

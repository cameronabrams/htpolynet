"""A cure that stops short of its target says so (it used to end silently, exit 0)."""
from htpolynet.cure.curecontroller import CureController


def controller(cum, desired=90, maxb=100, failed=False, max_iter=50):
    cc = CureController({'controls': {'max_iterations': max_iter}})
    cc.state.max_nxlinkbonds = maxb
    cc.state.desired_nxlinkbonds = desired
    cc.state.cum_nxlinkbonds = cum
    cc.state.iter = 7
    cc.state.current_radius = 1.25
    cc.search_failed = failed
    return cc


def test_reaching_the_target_is_not_a_shortfall():
    assert controller(90).shortfall() is None


def test_running_out_of_iterations_names_max_iterations():
    msg = controller(60, max_iter=12).shortfall()
    assert '60 of 90 bonds' in msg and 'max_iterations (12)' in msg
    assert '0.600 against a target of 0.900' in msg


def test_a_failed_search_names_the_radius_and_iteration():
    msg = controller(60, failed=True).shortfall()
    assert 'no eligible bond' in msg and '1.25 nm' in msg and 'iteration 7' in msg

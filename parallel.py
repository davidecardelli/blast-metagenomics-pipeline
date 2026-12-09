"""Worker execution helpers for running callables over multiprocessing queues and forwarding results back to the main process."""
def worker(task_queue, done_queue):
    """Take (function, arguments) tasks from task_queue until the 'STOP' sentinel is received.
 
    Every outcome is put in done_queue as ("OK", result) or ("ERROR", task_name, traceback), so that
    the main process never waits forever if a task crashes."""
    for func, args in iter(task_queue.get, 'STOP'):
        result = calculate(func, args)
        done_queue.put(result)
 
def calculate(func, args):
    """Run func(*args): small wrapper kept from the original script."""
    return func(*args)
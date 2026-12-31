package dev.geolite;

/** Slice bounds are checked once. Only the exceptional path constructs a diagnostic. */
final class Batch {
    private Batch() {}

    static int end(double[] data, int offset, int count, int stride) {
        if (offset < 0 || count < 0 || offset > data.length || count > (data.length - offset) / stride)
            throw new IndexOutOfBoundsException();
        return offset + count * stride;
    }

    static RuntimeException failure(int index, RuntimeException cause) {
        String message = "Invalid point " + index + ": " + cause.getMessage();
        if (cause instanceof ArithmeticException) {
            ArithmeticException error = new ArithmeticException(message);
            error.initCause(cause);
            return error;
        }
        return new IllegalArgumentException(message, cause);
    }
}

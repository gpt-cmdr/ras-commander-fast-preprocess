using System;
using System.Globalization;
using System.Text;
class X86Oracle {
    static void Main() {
        if (IntPtr.Size != 4) throw new Exception("x86 required");
        Console.Error.WriteLine(Environment.Version + " x86");
        using (var writer = new System.IO.StreamWriter(Console.OpenStandardOutput(), new UTF8Encoding(false), 65536)) {
            writer.NewLine = "\n";
            string line;
            while ((line = Console.ReadLine()) != null) {
                try {
                    double value = Double.Parse(line, NumberStyles.Float, CultureInfo.InvariantCulture);
                    writer.WriteLine(BitConverter.DoubleToInt64Bits(value).ToString("x16",CultureInfo.InvariantCulture));
                } catch (OverflowException) { writer.WriteLine("overflow"); }
                catch (FormatException) { writer.WriteLine("syntax"); }
            }
        }
    }
}

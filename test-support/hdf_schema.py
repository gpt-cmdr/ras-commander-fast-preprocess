
"""Read inline datatype messages for the cold-chain HDF5 comparison."""

import struct

import h5py


def _uint(data):
    return int.from_bytes(data, "little")


class RawHeaders:
    def __init__(self, raw, hdf):
        self.raw = raw
        self.base = hdf.userblock_size
        self.cache = {}
        superblock = self.read_at(self.base, 16)
        if superblock[:8] != b"\x89HDF\r\n\x1a\n":
            raise ValueError("missing HDF5 superblock")
        version = superblock[8]
        if version in (0, 1):
            self.offset_size, self.length_size = superblock[13:15]
        elif version in (2, 3):
            self.offset_size, self.length_size = superblock[9:11]
        else:
            raise ValueError(f"unsupported HDF5 superblock version {version}")

    def read_at(self, offset, size):
        self.raw.seek(offset)
        data = self.raw.read(size)
        if len(data) != size:
            raise ValueError(f"truncated HDF5 metadata at {offset}")
        return data

    def messages(self, address):
        start = self.base + address
        prefix = self.read_at(start, 16)
        legacy = prefix[:2] == b"\x01\x00"
        if legacy:
            header_size = 8
            block = (start + 16, _uint(prefix[8:12]))
        elif prefix[:5] == b"OHDR\x02":
            flags = prefix[5]
            width = 1 << (flags & 3)
            length_at = start + 6 + (16 if flags & 32 else 0) + (4 if flags & 16 else 0)
            header_size = 6 if flags & 4 else 4
            block = (length_at + width, _uint(self.read_at(length_at, width)))
        else:
            raise ValueError(f"unsupported HDF5 object header at {start}")

        pending = [block]
        visited = set()
        for offset, size in pending:
            if offset in visited:
                raise ValueError(f"cyclic HDF5 object header at {offset}")
            visited.add(offset)
            data = self.read_at(offset, size)
            pos = 0
            while pos + header_size <= size:
                kind, length, flag = struct.unpack_from("<HHB" if legacy else "<BHB", data, pos)
                pos += header_size
                message = data[pos:pos + length]
                if len(message) != length or (legacy and length % 8):
                    raise ValueError(f"invalid HDF5 message size at {offset + pos}")
                pos += length
                if kind == 0x10:
                    n, m = self.offset_size, self.length_size
                    addr = self.base + _uint(message[:n])
                    count = _uint(message[n:n + m])
                    if not legacy:
                        if count < 8 or self.read_at(addr, 4) != b"OCHK":
                            raise ValueError(f"invalid HDF5 continuation at {addr}")
                        addr, count = addr + 4, count - 8
                    pending.append((addr, count))
                else:
                    yield kind, flag, message

    def types(self, obj):
        address = h5py.h5o.get_info(obj.id).addr
        if address not in self.cache:
            dataset = None
            attrs = {}
            for kind, flag, message in self.messages(address):
                if kind == 3:
                    if flag & 2:
                        raise ValueError(f"shared dataset datatype at {obj.name}")
                    dataset = message.hex()
                elif kind == 12:
                    name, dtype = _attribute_type(message)
                    attrs[name] = dtype.hex()
            if attrs.keys() != set(obj.attrs):
                raise ValueError(f"unsupported attribute storage at {obj.name}")
            if isinstance(obj, h5py.Dataset) and dataset is None:
                raise ValueError(f"missing dataset datatype at {obj.name}")
            self.cache[address] = (dataset, attrs)
        return self.cache[address]


def _attribute_type(message):
    version, flags, name_size, type_size, _ = struct.unpack_from("<BBHHH", message)
    if version not in (1, 2, 3) or (version > 1 and flags & 1):
        raise ValueError("unsupported HDF5 attribute datatype message")
    start = 9 if version == 3 else 8
    name = message[start:start + name_size]
    if not name.endswith(b"\0"):
        raise ValueError("invalid HDF5 attribute name")
    offset = start + (((name_size + 7) // 8) * 8 if version == 1 else name_size)
    dtype = message[offset:offset + type_size]
    if len(dtype) != type_size:
        raise ValueError("truncated HDF5 attribute datatype")
    return name[:-1].decode("utf-8"), dtype
